#pragma once
namespace grouped
{
inline void require(bool value, const char* message)
{
    if (!value) throw std::runtime_error(message);
}

struct Point
{
    V3D p = V3D::Zero(), v = V3D::Zero();
    void propagate(const V3D& a, double dt)
    {
        p += v * dt + .5 * a * dt * dt;
        v += a * dt;
    }
};
Point mean(const std::vector<ErrorStateKalmanFilter>& nodes, int begin = 0, int end = 4)
{
    Point out;
    for (int i = begin; i < end; ++i)
    {
        out.p += nodes[i].p / double(end - begin);
        out.v += nodes[i].v / double(end - begin);
    }
    return out;
}
}
#include "single_cell_raw_input.h"
