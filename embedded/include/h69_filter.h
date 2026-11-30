#pragma once
#include "reduced_filter.h"
namespace origami::embedded
{
template <class T> using H69GeoFilter = ReducedFilter<T, 6, true>;
template <class T> using Pair30GeoFilter = ReducedFilter<T, 2, true>;
} // namespace origami::embedded
