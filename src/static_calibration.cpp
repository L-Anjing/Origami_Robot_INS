#include "static_calibration.h"
namespace origami
{
double mean_bias_error_variance(double white, double walk, size_t count, double dt)
{
    if (!count || !std::isfinite(white) || !std::isfinite(walk) || !std::isfinite(dt) ||
        white < 0 || walk < 0 || dt <= 0)
        throw std::invalid_argument("Invalid calibration variance arguments");
    double n = count;
    // Error of a sample mean relative to the bias at its final sample, not its initial bias.
    return white * white / n + walk * walk * dt * (n - 1) * (2 * n - 1) / (6 * n);
}
} // namespace origami
