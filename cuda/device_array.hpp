#pragma once

#include <cstddef>
#include <cuda_runtime.h>

namespace excgrid::device {

/// Memory of the current device, freed at the end of the scope.
template <class T> class DeviceArray {
public:
    DeviceArray() = default;
    DeviceArray(const DeviceArray&) = delete;
    DeviceArray& operator=(const DeviceArray&) = delete;

    ~DeviceArray() {
        if (_data != nullptr)
        {
            cudaFree(_data);
        }
    }

    /// \returns False when the device has not enough memory.
    [[nodiscard]] bool Allocate(std::size_t count) noexcept {
        void* memory = nullptr;

        if (cudaMalloc(&memory, count * sizeof(T)) != cudaSuccess)
        {
            return false;
        }

        _data = static_cast<T*>(memory);
        _count = count;
        return true;
    }

    /// \returns False when the allocation or the copy fails.
    [[nodiscard]] bool Upload(const T* host, std::size_t count) noexcept {
        return Allocate(count) &&
               cudaMemcpy(_data, host, count * sizeof(T), cudaMemcpyHostToDevice) == cudaSuccess;
    }

    /// \returns False when the copy fails.
    [[nodiscard]] bool Download(T* host) const noexcept {
        return cudaMemcpy(host, _data, _count * sizeof(T), cudaMemcpyDeviceToHost) == cudaSuccess;
    }

    [[nodiscard]] T* Data() const noexcept {
        return _data;
    }

private:
    T* _data = nullptr;
    std::size_t _count = 0;
};

/// Whether a CUDA device is there.
[[nodiscard]] inline bool HasDevice() noexcept {
    int count = 0;
    return cudaGetDeviceCount(&count) == cudaSuccess && count > 0;
}

} // namespace excgrid::device
