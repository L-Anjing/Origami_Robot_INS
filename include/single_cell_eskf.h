#pragma once
#include "eskf.hpp"
#include <array>
namespace origami
{
// State layout per sensor: dp,dv,dtheta(right),dbg,dba. All cross blocks retained.
class SingleCellEskf
{
  public:
    std::vector<ErrorStateKalmanFilter> nodes;
    MatrixX P = MatrixX::Zero(60, 60);
    std::array<V3D, 4> levers;
    double length;
    double sigma_position, sigma_distance, gate2, gate3;
    size_t rejected = 0, accepted = 0;
    double last_nis = 0;
    MatrixX factor; // Full 60x60 square root; Joseph QR avoids covariance cancellation.
    SingleCellEskf(const Json& config, const Json& geometry);
    // Initialization only: static mean calibration replaces the uncalibrated gyro-bias prior.
    void initialize_gyro_bias_variance(Scalar variance);
    void propagate(const std::array<V3D, 4>& gyro, const std::array<V3D, 4>& force, double dt);
    std::pair<VectorX, MatrixX> constraint(bool distance) const;
    bool update(bool distance);
    void inject(const VectorX& dx);
};
} // namespace origami
