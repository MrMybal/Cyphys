#pragma once

#include <cstdint>
#include <string>
#include <utility>

namespace cyphys {

enum class StatusCode : uint32_t {
    Ok = 0,
    InvalidArgument,
    InvalidHandle,
    OutOfMemory,
    CapacityExceeded,
    CorruptData,
    UnsupportedVersion,
    UnsupportedFeature,
    NotFound,
    InternalError,
};

struct Status {
    StatusCode code = StatusCode::Ok;
    std::string message;

    [[nodiscard]] bool ok() const noexcept {
        return code == StatusCode::Ok;
    }

    [[nodiscard]] explicit operator bool() const noexcept {
        return ok();
    }

    [[nodiscard]] static Status Ok() {
        return Status{StatusCode::Ok, {}};
    }

    [[nodiscard]] static Status Error(StatusCode c, std::string msg = {}) {
        return Status{c, std::move(msg)};
    }
};

template <typename T>
struct Result {
    Status status;
    T value{};

    [[nodiscard]] bool ok() const noexcept {
        return status.ok();
    }

    [[nodiscard]] explicit operator bool() const noexcept {
        return ok();
    }

    [[nodiscard]] static Result<T> Ok(T val) {
        return Result<T>{Status::Ok(), std::move(val)};
    }

    [[nodiscard]] static Result<T> Error(StatusCode c, std::string msg = {}) {
        return Result<T>{Status::Error(c, std::move(msg)), T{}};
    }
};

} // namespace cyphys
