#pragma once

#include <memory>
#include <type_traits>
#include <utility>

namespace cyphys {

template <typename Signature>
class FunctionRef;

/// Non-owning, non-allocating reference to a callable (C++26 std::function_ref subset).
/// The referenced callable must outlive the FunctionRef: pass lambdas directly as call arguments,
/// never store a FunctionRef built from a temporary. Used by per-leaf / per-triangle query callbacks so
/// traversal never constructs a std::function (no heap allocation, no type-erasure copy).
template <typename R, typename... Args>
class FunctionRef<R(Args...)> {
public:
    FunctionRef() = delete;

    template <typename F,
              typename = std::enable_if_t<!std::is_same_v<std::remove_cvref_t<F>, FunctionRef>
                                          && std::is_invocable_r_v<R, F&, Args...>>>
    FunctionRef(F&& f) noexcept // NOLINT(google-explicit-constructor): implicit like std::function_ref
        : obj_(const_cast<void*>(static_cast<const void*>(std::addressof(f)))),
          call_([](void* obj, Args... args) -> R {
              return (*static_cast<std::remove_reference_t<F>*>(obj))(std::forward<Args>(args)...);
          }) {}

    R operator()(Args... args) const {
        return call_(obj_, std::forward<Args>(args)...);
    }

private:
    void* obj_;
    R (*call_)(void*, Args...);
};

} // namespace cyphys
