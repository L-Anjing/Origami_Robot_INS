#pragma once
#include "estimator_types.h"
#include "state_coordinates.h"
#include <Eigen/QR>
namespace origami::embedded
{
// Fixed-capacity square-root backend. All storage belongs to the estimator.
// State errors x=D*y. A factor of P_y is propagated by QR, never by P-KHP.
template <class T, int N, int Noise, int Obs> class NumericBackend
{
  public:
    using Square = Eigen::Matrix<T, N, N>;
    using Vector = Eigen::Matrix<T, N, 1>;
    using Observation = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic,
                                      (Obs == 1 ? Eigen::RowMajor : Eigen::ColMajor), Obs, N>;
    using Measurement = Eigen::Matrix<T, Eigen::Dynamic, 1, 0, Obs, 1>;
    using Small = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, 0, Obs, Obs>;
    using Gain = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, 0, N, Obs>;
    static constexpr int Width = N + (Noise > Obs ? Noise : Obs);
    using Tall = Eigen::Matrix<T, Eigen::Dynamic, Eigen::Dynamic, 0, Width, N>;
    Vector scale = Vector::Ones(), correction = Vector::Zero();
    Square L = Square::Zero();

  private:
    Tall columns_;

    Square product_, reset_;
    Observation H_, U_;
    Small S_;
    Gain K_, cross_;
    Eigen::LDLT<Small> solve_;
    void factor(int width)
    {
        // Unblocked Householder QR uses the owned buffer. Eigen's blocked QR allocates
        // a dynamic panel workspace even when its input has fixed maximum dimensions.
        for (int k = 0; k < N; ++k)
        {
            T norm2 = 0;
            for (int r = k; r < width; ++r)
                norm2 += columns_(r, k) * columns_(r, k);
            if (norm2 == T(0))
                continue;
            T alpha = columns_(k, k), beta = -std::copysign(std::sqrt(norm2), alpha),
              tau = (beta - alpha) / beta, den = alpha - beta;
            for (int r = k + 1; r < width; ++r)
                columns_(r, k) /= den;
            columns_(k, k) = beta;
            for (int j = k + 1; j < N; ++j)
            {
                T dot = columns_(k, j);
                for (int r = k + 1; r < width; ++r)
                    dot += columns_(r, k) * columns_(r, j);
                dot *= tau;
                columns_(k, j) -= dot;
                for (int r = k + 1; r < width; ++r)
                    columns_(r, j) -= columns_(r, k) * dot;
            }
        }
        L.setZero();
        for (int i = 0; i < N; ++i)
            for (int j = 0; j <= i; ++j)
                L(i, j) = columns_(j, i);
    }

  public:
    int navigation_blocks = 1;
    size_t updates = 0, failures = 0;
    void initialize(const Square &physical_columns)
    {
        updates = failures = 0;
        correction.setZero();
        L = scale.cwiseInverse().asDiagonal() * physical_columns;
        difference_rows(L, navigation_blocks);
    }
    template <class W> bool propagate(const Square &phi, const W &noise)
    {
        const int w = noise.cols();
        if (w > Noise)
            return false;
        reset_.noalias() = scale.cwiseInverse().asDiagonal() * phi * scale.asDiagonal();
        common_columns(reset_, navigation_blocks);
        difference_rows(reset_, navigation_blocks);
        product_.noalias() = reset_ * L;
        columns_.resize(N + w, N);
        columns_.topRows(N) = product_.transpose();
        columns_.bottomRows(w) = (scale.cwiseInverse().asDiagonal() * noise).transpose();
        for (int i = 1; i < navigation_blocks; ++i)
            columns_.block(N, 15 * i, w, 6) -= columns_.block(N, 0, w, 6);
        factor(N + w);
        if (!L.allFinite())
        {
            ++failures;
            return false;
        }
        return true;
    }
    template <class H, class R, class V> bool gate(const H &h, const R &r, const V &v, T limit)
    {
        H_ = h * scale.asDiagonal();
        common_columns(H_, navigation_blocks);
        U_.noalias() = H_ * L;
        S_.noalias() = U_ * U_.transpose();
        S_.diagonal() += v;
        solve_.compute(S_);
        if (solve_.info() != Eigen::Success || !solve_.isPositive())
        {
            ++failures;
            return false;
        }
        return r.dot(solve_.solve(r)) <= limit;
    }
    // Independent observations only. Shared IMU data must use a joint-noise model.
    bool update(const Observation &H, const Measurement &residual, const Measurement &variance)
    {
        int m = residual.size();
        if (m == 0)
            return true;
        if (m > Obs || H.rows() != m || variance.size() != m || (variance.array() <= 0).any())
            return false;
        H_ = H * scale.asDiagonal();
        common_columns(H_, navigation_blocks);
        U_.noalias() = H_ * L;
        S_.noalias() = U_ * U_.transpose();
        S_.diagonal() += variance;
        solve_.compute(S_);
        if (solve_.info() != Eigen::Success || !solve_.isPositive())
        {
            ++failures;
            return false;
        }
        cross_.noalias() = L * U_.transpose();
        K_ = solve_.solve(cross_.transpose()).transpose();
        correction = K_ * residual;
        common_rows(correction, navigation_blocks);
        correction = scale.asDiagonal() * correction;
        product_.noalias() = K_ * U_;
        product_ = L - product_;
        columns_.resize(N + m, N);
        columns_.topRows(N) = product_.transpose();
        columns_.bottomRows(m) = (K_ * variance.cwiseSqrt().asDiagonal()).transpose();
        factor(N + m);
        ++updates;
        return correction.allFinite() && L.allFinite();
    }
    void attitude_reset(int offset, const V3<T> &dx)
    {
        M3<T> J = right_jacobian<T>(dx);
        L.template middleRows<3>(offset) = (J * L.template middleRows<3>(offset)).eval();
    }
    const Square &physical_factor()
    {
        product_ = L;
        common_rows(product_, navigation_blocks);
        product_ = scale.asDiagonal() * product_;
        return product_;
    }
    const Square &physical_covariance()
    {
        physical_factor();
        reset_.noalias() = product_ * product_.transpose();
        return reset_;
    }
    static constexpr size_t storage_bytes() { return sizeof(NumericBackend); }
};
} // namespace origami::embedded
