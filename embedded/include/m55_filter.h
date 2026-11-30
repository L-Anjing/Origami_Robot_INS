#pragma once
#include "reduced_filter.h"
namespace origami::embedded
{
template <class T> using M55FkFilter = ReducedFilter<T, 6, false>;
template <class T> using Pair23FkFilter = ReducedFilter<T, 2, false>;
} // namespace origami::embedded
