#pragma once
#include "imu_noise.h"
#include "kinematic_constraints.h"
namespace origami
{
// imu_count selects S0..S(N-1); legacy explicit subsets remain supported.
Json normalize_multi_imu_config(const Json&);
struct InnovationRecord
{
    Scalar time = 0, nis = 0, correction_norm = 0, bias_change_norm = 0;
    std::string kind;
    int joint = -1;
    bool accepted = false;
    VectorX innovation;
};
struct JointRuntime
{
    Scalar propagation_s = 0, position_update_s = 0, axis_update_s = 0, total_update_s = 0;
    size_t propagation_count = 0, update_count = 0;
};
class MultiImuEskf
{
    Json config_;
    Model model_;
    std::array<bool, 6> selected_{};
    bool shape_state_;
    size_t sample_ = 0;
    int node_count_ = 6;
    MatrixX phi_, process_noise_;
    bool scaled_ = false, square_root_ = false, relative_frame_ = false;
    void refresh_physical_covariance();
    MatrixX factor_;
    VectorX scale_;
    MatrixX normalized_p_;
    void inject(const VectorX&);

  public:
    std::vector<ErrorStateKalmanFilter> nodes;
    MatrixX P;
    std::array<double, 5> angles{};
    JointRuntime runtime;
    size_t gate_solver_failures = 0;
    double first_solver_failure_time = -1;
    std::vector<InnovationRecord> last_innovations;
    VectorX last_correction;
    explicit MultiImuEskf(const Json&, const Model&);
    void propagate(const ImuMeasurements&, Scalar dt);
    void update(Scalar time);
    const MatrixX& last_transition() const
    {
        return phi_;
    }
    const MatrixX& last_process_noise() const
    {
        return process_noise_;
    }
    Json diagnostics() const;
    MatrixX covariance_factor() const;
    bool active(int i) const
    {
        return selected_.at(i);
    }
    bool shape_state() const
    {
        return shape_state_;
    }
};
} // namespace origami
