#pragma once
#include "common_lib.h"
namespace origami
{
double mean_bias_error_variance(double white_std, double walk_density, size_t samples, double dt);
}
