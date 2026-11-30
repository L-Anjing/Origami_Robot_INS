#pragma once
#include "so3_math.h"
namespace origami
{
struct SixAxisAhrs
{
    Quaterniond q = Quaterniond::Identity();
    M3D feedback = M3D::Identity(), biasFeedback = M3D::Zero();
    Scalar reliable = 0;
    bool used = false;
    void update(const V3D& omega, const V3D& force, Scalar dt, const Json& c, Scalar gravity,
                bool allowed, bool gyroOnly = false);
};
struct Update
{
    bool accepted = false, rejected = false, positionRejected = false;
    Scalar nis = 0, proposed = 0;
};
class ErrorStateKalmanFilter
{
  public:
    V3D p = V3D::Zero(), v = V3D::Zero(), bg = V3D::Zero(), ba = V3D::Zero(),
        acceleration = V3D::Zero();
    SixAxisAhrs attitude;
    Matrix15d P = Matrix15d::Zero(), transition = Matrix15d::Identity();
    Matrix15d process_noise = Matrix15d::Zero();
    Eigen::Matrix<Scalar, 15, 12> noise_mapping = Eigen::Matrix<Scalar, 15, 12>::Zero();
    Eigen::Matrix<Scalar, 12, 1> noise_variance = Eigen::Matrix<Scalar, 12, 1>::Zero();
    Vector15d injection = Vector15d::Zero();
    ErrorStateKalmanFilter(const Json& config, bool covariance = true,
                           bool constantAcceleration = false, bool prescribed = false,
                           bool gyroOnly = false);
    void propagate(const V3D& gyro, const V3D& force, Scalar dt, bool allowed = true,
                   Scalar noiseMultiplier = 1,
                   const std::optional<Quaterniond>& debug = std::nullopt);
    Update zupt(bool candidate, bool valid = true,
                std::optional<Scalar> maxPosition = std::nullopt);
    Json snapshot() const;
    void check_covariance() const;

  private:
    Json c_;
    bool covariance_, constant_, prescribed_, gyroOnly_;
    Scalar gravity_;
};
} // namespace origami
