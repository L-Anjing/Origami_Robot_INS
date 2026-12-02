#pragma once
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <array>
#include <cmath>
#include <cstdint>
#include <deque>
#include <memory>
#include <nlohmann/json.hpp>
#include <optional>
#include <vector>
#include <stdexcept>
namespace origami
{
using Json = nlohmann::json;
#ifdef ORIGAMI_FLOAT32
using Scalar = float;
#else
using Scalar = double;
#endif
using MatrixX = Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic>;
using VectorX = Eigen::Matrix<Scalar, Eigen::Dynamic, 1>;
using V3D = Eigen::Matrix<Scalar, 3, 1>;
using M3D = Eigen::Matrix<Scalar, 3, 3>;
using Matrix15d = Eigen::Matrix<Scalar, 15, 15>;
using Vector15d = Eigen::Matrix<Scalar, 15, 1>;
using Quaterniond = Eigen::Quaternion<Scalar>;
constexpr double pi = 3.14159265358979323846;
struct Sample
{
    int64_t stamp = 0;
    V3D force = V3D::Zero(), gyro = V3D::Zero();
    Quaterniond device = Quaterniond::Identity();
};
V3D vector3(const Json& value);
Json array(const MatrixX& value);
} // namespace origami
