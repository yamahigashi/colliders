#pragma once

#include <maya/MPoint.h>
#include <maya/MPointArray.h>
#include <maya/MVector.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "bellColliderRelaxKernel.h"
#include "skirtLegProfile.h"

struct TaperedSegment
{
    MPoint origin;
    MVector axis;
    MVector xHat;
    MVector zHat;
    double length = 0.0;
    double ringScaleX = 1.0;
    double ringScaleZ = 1.0;
    bool isCalf = false;
    SkirtLegProfile profile = SkirtLegProfile(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.5, 0.5, 0.0, 0.0);
    double distalWidth = 0.0;

    SkirtLegProfile::Radius radiusAt(double axial) const
    {
        const double t = (std::max)(0.0, (std::min)(1.0, axial / (std::max)(length, 1e-6)));
        const double s = isCalf ? profile.knee + t * (1.0 - profile.knee) : t * profile.knee;
        const auto r = profile.evaluate(s, length);
        return {r.x * ringScaleX, r.z * ringScaleZ};
    }
};

struct TaperedLiftCache
{
    std::array<std::vector<MVector>, 2> ownLift;
    std::array<std::vector<MVector>, 4> ownLiftDirs;
    std::array<bool, 4> ownLiftDirsValid = {false, false, false, false};

    void reset(unsigned int count)
    {
        ownLiftDirsValid = {false, false, false, false};
        for (auto &lift : ownLift)
            lift.assign(count, MVector(0.0, 0.0, 0.0));
    }

    void recordLift(size_t ringIndex, const MPointArray &points, const MPointArray &base)
    {
        if (ringIndex >= 2)
            return;
        auto &dest = ownLift[ringIndex];
        dest.resize(points.length());
        for (unsigned int i = 0; i < points.length(); ++i)
        {
            MPoint p = points[i];
            MPoint b = base[i];
            if (p.w != 1.0)
                p.cartesianize();
            if (b.w != 1.0)
                b.cartesianize();
            dest[i] = p - b;
        }
        ownLiftDirsValid[ringIndex] = false;
        ownLiftDirsValid[ringIndex + 2] = false;
    }

    const std::vector<MVector> &directions(const MPointArray &baseRow, const TaperedSegment &seg, size_t segIndex)
    {
        if (!ownLiftDirsValid[segIndex])
        {
            const auto &ownLiftForSide = ownLift[segIndex % 2];
            const double radius = (std::max)(seg.distalWidth, 1e-5);
            auto &dirs = ownLiftDirs[segIndex];
            dirs.resize(baseRow.length());
            for (unsigned int u = 0; u < baseRow.length(); ++u)
            {
                const MVector own = u < ownLiftForSide.size() ? ownLiftForSide[u] : MVector(0.0, 0.0, 0.0);
                const MVector perpendicular = own - seg.axis * (own * seg.axis);
                const MVector offset = baseRow[u] - seg.origin;
                const MVector radial = offset - seg.axis * (offset * seg.axis);
                const double length = perpendicular.length();
                const double ratio = (std::min)(1.0, (std::max)(0.0, length / (0.5 * radius)));
                const double weight = (ratio * ratio) * (3.0 - 2.0 * ratio);
                const MVector rest = radial.length() > 1e-5 ? radial.normal() * radius : MVector(0.0, 0.0, 0.0);
                dirs[u] = perpendicular + rest * (1.0 - weight);
                if (length > 1e-5 && radial.length() > 1e-5 &&
                    dirs[u].length() < 0.25 * (std::min)(length, radius))
                    dirs[u] = weight >= 0.5 ? perpendicular : rest;
            }
            ownLiftDirsValid[segIndex] = true;
        }
        return ownLiftDirs[segIndex];
    }
};

inline BellColliderRelax::Vector<BellColliderRelax::Scalar> relaxTaperedDirectional(
    const BellColliderRelax::Vector<BellColliderRelax::Scalar> &raw,
    const BellColliderRelax::Vector<BellColliderRelax::Scalar> &cartesian,
    const BellColliderRelax::Ring<BellColliderRelax::Scalar> &ring,
    const BellColliderRelax::Vector<BellColliderRelax::Scalar> &direction,
    double betaScale, double centerFadeRho)
{
    using namespace BellColliderRelax;
    const auto smooth = [](double ratio) {
        const double t = (std::min)(1.0, (std::max)(0.0, ratio));
        return t * t * (3.0 - 2.0 * t);
    };
    const double axial = (cartesian - ring.origin).dot(ring.normal);
    const auto radial = (cartesian - ring.normal * axial) - ring.translation;
    const auto &x = ring.inverseColumns[0];
    const auto &z = ring.inverseColumns[2];
    const double rx = radial.dot(x);
    const double rz = radial.dot(z);
    const double c2 = rx * rx + rz * rz - 1.0;
    if (!(c2 < 0.0) || (ring.capAtRingOrigin && axial <= 0.0))
        return raw;

    const auto perpendicular = direction - ring.normal * direction.dot(ring.normal);
    const double magnitude = perpendicular.length();
    Vector<Scalar> v = radial;
    double radius = 1.0;
    double shiftWeight = 0.0;
    if (magnitude > 1e-5)
    {
        const auto unit = perpendicular * (1.0 / magnitude);
        const double ux = unit.dot(x);
        const double uz = unit.dot(z);
        const double norm = ux * ux + uz * uz;
        if (norm > 0.0 && std::isfinite(norm))
        {
            radius = 1.0 / std::sqrt(norm);
            shiftWeight = smooth(magnitude / radius);
            v = radial - unit * (-0.5 * shiftWeight * betaScale * radius);
        }
    }
    const double vLength = v.length();
    if (!(vLength > 1e-5))
        return raw;
    const auto q = v * (1.0 / vLength);
    const double qx = q.dot(x);
    const double qz = q.dot(z);
    const double a = qx * qx + qz * qz;
    if (!(a > 1e-12))
        return raw;
    const double b = 2.0 * (rx * qx + rz * qz);
    const double distance = (-b + std::sqrt((std::max)(0.0, b * b - 4.0 * a * c2))) / (2.0 * a);
    if (!(distance > 0.0))
        return raw;
    const double g = 1.0 - shiftWeight * (1.0 - smooth(vLength / (centerFadeRho * radius)));
    const auto delta = ((q * distance) * g) * ring.collision;
    return {raw.x + delta.x, raw.y + delta.y, raw.z + delta.z};
}

inline void relaxTaperedSegment(MPointArray &points, const TaperedSegment &seg, double collision, bool capAtOrigin,
                                const std::vector<MVector> &directions,
                                const std::vector<double> &betaScales = {}, bool proximalBand = true,
                                double centerFadeRho = 0.15)
{
    if (!(collision > 1e-5) || !(seg.length > 1e-6) || !(seg.distalWidth > 1e-6))
        return;
    using namespace BellColliderRelax;
    Ring<Scalar> ring{};
    ring.origin = ring.translation = {seg.origin.x, seg.origin.y, seg.origin.z};
    ring.normal = {seg.axis.x, seg.axis.y, seg.axis.z};
    ring.collision = collision;
    ring.capAtRingOrigin = capAtOrigin && !proximalBand;
    const double proximalWidth = proximalBand && capAtOrigin ? 0.25 * seg.distalWidth : 0.0;
    const auto prepareStation = [&](const MPoint &p) {
        const double axial = (p - seg.origin) * seg.axis;
        if ((capAtOrigin && axial <= -proximalWidth) || axial >= seg.length + seg.distalWidth)
            return false;
        const auto r = seg.radiusAt(axial);
        if (r.x <= 1e-5 || r.z <= 1e-5)
            return false;
        const auto x = seg.xHat / r.x;
        const auto z = seg.zHat / r.z;
        ring.inverseColumns[0] = {x.x, x.y, x.z};
        ring.inverseColumns[2] = {z.x, z.y, z.z};
        const double fade = (std::max)(0.0, (axial - seg.length) / seg.distalWidth);
        ring.collision = collision * (1.0 - fade * fade * (3.0 - 2.0 * fade));
        if (axial < 0.0 && proximalWidth > 0.0)
        {
            const double t = (std::max)(0.0, (std::min)(1.0, (axial + proximalWidth) / (std::max)(proximalWidth, 1e-6)));
            ring.collision *= t * t * (3.0 - 2.0 * t);
        }
        return true;
    };
    for (unsigned int u = 0; u < points.length(); ++u)
    {
        MPoint p = points[u];
        if (p.w != 1.0)
            p.cartesianize();
        if (!prepareStation(p))
            continue;
        const MVector d = u < directions.size() ? directions[u] : MVector(0.0, 0.0, 0.0);
        auto &raw = points[u];
        const Vector<Scalar> rawVector{raw.x, raw.y, raw.z};
        const Vector<Scalar> cartesian{p.x, p.y, p.z};
        const Vector<Scalar> direction{d.x, d.y, d.z};
        const double beta = u < betaScales.size() ? betaScales[u] : 1.0;
        const auto result = centerFadeRho == 0.75
                                ? relax<Scalar>(rawVector, cartesian, ring, direction, beta)
                                : relaxTaperedDirectional(rawVector, cartesian, ring, direction, beta, centerFadeRho);
        raw.x = result.x;
        raw.y = result.y;
        raw.z = result.z;
    }
}
