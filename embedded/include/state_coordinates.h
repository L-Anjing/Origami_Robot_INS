#pragma once
#include <Eigen/Core>
namespace origami::embedded
{
// Exact common/difference coordinates for INS translation and velocity errors.
// x_i=y_i+y_0 (i>0), x_0=y_0. Attitude and bias coordinates are unchanged.
// This keeps large unobservable common motion out of tiny hinge innovations.
template <class Derived> void difference_rows(Eigen::MatrixBase<Derived> &a, int blocks)
{
    for (int i = 1; i < blocks; ++i)
        a.template middleRows<6>(15 * i) -= a.template topRows<6>();
}
template <class Derived> void common_rows(Eigen::MatrixBase<Derived> &a, int blocks)
{
    for (int i = 1; i < blocks; ++i)
        a.template middleRows<6>(15 * i) += a.template topRows<6>();
}
template <class Derived> void common_columns(Eigen::MatrixBase<Derived> &a, int blocks)
{
    for (int i = 1; i < blocks; ++i)
        a.template leftCols<6>() += a.template middleCols<6>(15 * i);
}
} // namespace origami::embedded
