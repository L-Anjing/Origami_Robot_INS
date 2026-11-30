#pragma once
#include <cstdlib>
#include <cstring>
#include <pthread.h>
#include <stdexcept>
namespace origami::embedded
{
// Host-only stack watermark. It includes pthread entry/exit overhead and is an
// observed written-stack watermark for the exercised calls, not a static worst-case proof.
struct StackProbe
{
    size_t stack_bytes = 0;
    bool passed = false;
};
template <class Call> StackProbe probe_stack(Call &call)
{
    constexpr size_t bytes = 2 * 1024 * 1024;
    void *memory = nullptr;
    if (posix_memalign(&memory, 4096, bytes))
        throw std::runtime_error("stack probe allocation failed");
    std::memset(memory, 0xa5, bytes);
    pthread_attr_t attr;
    pthread_attr_init(&attr);
    pthread_attr_setguardsize(&attr, 0);
    if (pthread_attr_setstack(&attr, memory, bytes))
    {
        pthread_attr_destroy(&attr);
        std::free(memory);
        throw std::runtime_error("stack probe configuration failed");
    }
    struct Data
    {
        Call *call;
        bool ok = false;
    };
    Data data{&call};
    pthread_t thread;
    int error = pthread_create(
        &thread, &attr,
        [](void *p) -> void *
        {
            auto *d = static_cast<Data *>(p);
            d->ok = (*d->call)();
            return nullptr;
        },
        &data);
    pthread_attr_destroy(&attr);
    if (error)
    {
        std::free(memory);
        throw std::runtime_error("stack probe thread creation failed");
    }
    pthread_join(thread, nullptr);
    size_t first = 0;
    auto *p = static_cast<unsigned char *>(memory);
    while (first < bytes && p[first] == 0xa5)
        ++first;
    StackProbe result{bytes - first, data.ok};
    std::free(memory);
    return result;
}
} // namespace origami::embedded
