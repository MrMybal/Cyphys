#pragma once

#include "cyphys/core/Status.h"
#include "cyphys/core/Types.h"
#include <cyskalyr/geom/Aabb.h>
#include <cyskalyr/linear/Mat3.h>
#include <cyskalyr/linear/Quat.h>
#include <cyskalyr/linear/RigidTransform.h>
#include <cyskalyr/linear/Vec3.h>
#include <cyskalyr/lwc/WorldRigidTransform.h>

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <memory>
#include <type_traits>
#include <vector>

namespace cyphys {

class Shape;

/// A moment of a simulation, to come back to: the network rolls back and plays again, a game saves and loads. What is
/// restored goes on exactly as it would have, to the last bit: with the transforms and the velocities, the state holds
/// the impulses the contacts and the joints start from, the sleep timers, the free slots (so the next body gets the
/// same id), the pairs and the contact events under way.
///
///     SavedState state;
///     StateWriter out(state);
///     world.saveState(out);
///     joints.saveState(out);     // then the vehicles, characters, soft bodies, ragdolls... if there are any
///     ...
///     StateReader in(state);
///     if (!world.restoreState(in) || !joints.restoreState(in)) { ... }     // in the same order
///
/// The settings are not in it (PhysicsWorldConfig but for the gravity, CharacterSettings, VehicleDesc, XpbdSettings...):
/// restore into objects made with the same ones. Nor are the listener and the hooks. The number of threads does not
/// matter. Saving again into the same SavedState reuses its memory.
///
/// To write a state to a file or send it, write `bytes` as they are, and what names each shape of `shapes` in the game,
/// in order; to read it back, fill `shapes` with the same shapes in the same order. Two equal states have equal bytes.
/// The bytes are those of a little-endian machine, and of this format: a state is refused by a library whose format
/// differs (kSavedStateVersion).
struct SavedState {
    std::vector<std::byte> bytes;
    /// The shapes of the bodies, each once, in the order the bytes first name them.
    std::vector<std::shared_ptr<const Shape>> shapes;
};

inline constexpr uint32_t kSavedStateVersion = 2;

static_assert(std::endian::native == std::endian::little, "SavedState is little-endian");
static_assert(sizeof(cyskalyr::Vec3) == 12 && sizeof(cyskalyr::DVec3) == 24 && sizeof(cyskalyr::Quat) == 16
                  && sizeof(cyskalyr::Mat3) == 36 && sizeof(cyskalyr::DAabb) == 48,
              "values of a SavedState have no padding");

/// Values that go to a state as they are in memory: without padding, whose bytes would be anything. A structure made of
/// such values and without padding says so with a member kPlainState.
template <typename T>
inline constexpr bool kPlainStateValue = (std::is_arithmetic_v<T> && !std::is_same_v<T, bool>) || std::is_enum_v<T>
    || std::is_same_v<T, cyskalyr::Vec3> || std::is_same_v<T, cyskalyr::DVec3> || std::is_same_v<T, cyskalyr::Quat>
    || std::is_same_v<T, cyskalyr::Mat3> || std::is_same_v<T, cyskalyr::DAabb> || requires { T::kPlainState; };
template <typename Tag>
inline constexpr bool kPlainStateValue<Handle<Tag>> = true;

/// Writes a state from its beginning. See SavedState.
class StateWriter {
public:
    explicit StateWriter(SavedState& out);

    /// Starts the part of one object: its tag, and the version of the format.
    void begin(uint32_t tag);

    template <typename T>
        requires kPlainStateValue<T>
    void operator()(const T& v) {
        raw(&v, sizeof(T));
    }
    void operator()(bool v) { (*this)(static_cast<uint8_t>(v ? 1 : 0)); }
    void operator()(const cyskalyr::RigidTransform& tf) {
        (*this)(tf.translation);
        (*this)(tf.rotation);
    }
    void operator()(const cyskalyr::WorldRigidTransform& tf) {
        (*this)(tf.translation);
        (*this)(tf.rotation);
    }
    template <typename T>
        requires kPlainStateValue<T>
    void array(const T* values, size_t count) {
        raw(values, count * sizeof(T));
    }
    /// The number of values, then the values.
    template <typename T>
    void list(const std::vector<T>& values) {
        (*this)(static_cast<uint32_t>(values.size()));
        array(values.data(), values.size());
    }
    /// One value of type T per index: of(0), of(1)...
    template <typename T, typename Of>
        requires kPlainStateValue<T>
    void column(size_t count, Of&& of) {
        std::byte* const to = append(count * sizeof(T));
        for (size_t i = 0; i < count; ++i) {
            const T v = of(i);
            std::memcpy(to + i * sizeof(T), &v, sizeof(T));
        }
    }
    /// The number of a shape in the state (0: no shape), which goes there with it.
    [[nodiscard]] uint32_t numberOf(const std::shared_ptr<const Shape>& shape);

    void raw(const void* data, size_t size) {
        if (size != 0) std::memcpy(append(size), data, size);
    }
    /// Room for `size` bytes, to fill before anything else is written.
    [[nodiscard]] std::byte* append(size_t size) {
        const size_t at = out_.bytes.size();
        out_.bytes.resize(at + size);
        return out_.bytes.data() + at;
    }

private:
    SavedState& out_;
    std::vector<uint32_t> table_; // open addressing: number of a shape + 1 by the hash of its address, 0: free
};

/// Reads a state in the order it was written. The bytes may come from a file or from the network: nothing is trusted.
/// What does not fit makes the reader fail, once and for all; an object whose restoreState fails is left as it was.
class StateReader {
public:
    explicit StateReader(const SavedState& in) noexcept : in_(in) {}

    /// False when the next part is not that of such an object, or is of another format.
    bool begin(uint32_t tag);

    template <typename T>
        requires kPlainStateValue<T>
    void operator()(T& v) noexcept {
        if (const std::byte* const p = take(sizeof(T)); p != nullptr) {
            std::memcpy(static_cast<void*>(&v), p, sizeof(T));
        }
    }
    void operator()(bool& v) noexcept {
        uint8_t b = 0;
        (*this)(b);
        v = b != 0;
    }
    void operator()(cyskalyr::RigidTransform& tf) noexcept {
        (*this)(tf.translation);
        (*this)(tf.rotation);
    }
    void operator()(cyskalyr::WorldRigidTransform& tf) noexcept {
        (*this)(tf.translation);
        (*this)(tf.rotation);
    }
    /// An array of T of the state, read where it is.
    template <typename T>
    struct Array {
        const std::byte* data = nullptr;
        size_t count = 0;

        [[nodiscard]] T operator[](size_t i) const noexcept {
            T v;
            std::memcpy(static_cast<void*>(&v), data + i * sizeof(T), sizeof(T));
            return v;
        }
        void copyTo(T* out) const noexcept {
            if (count != 0) std::memcpy(static_cast<void*>(out), data, count * sizeof(T));
        }
    };
    template <typename T>
        requires kPlainStateValue<T>
    [[nodiscard]] Array<T> array(size_t count) noexcept {
        const std::byte* const p = count <= remaining() / sizeof(T) ? take(count * sizeof(T)) : nullptr;
        if (p == nullptr && count != 0) fail();
        return p != nullptr ? Array<T>{p, count} : Array<T>{};
    }
    template <typename T>
    [[nodiscard]] Array<T> list() noexcept {
        uint32_t count = 0;
        (*this)(count);
        return array<T>(count);
    }
    template <typename T>
    void list(std::vector<T>& out) {
        const Array<T> values = list<T>();
        out.resize(values.count);
        values.copyTo(out.data());
    }
    /// The shape of a number given by StateWriter::numberOf; null for 0. The number must be a valid one.
    [[nodiscard]] const std::shared_ptr<const Shape>& shape(uint32_t number) const noexcept {
        static const std::shared_ptr<const Shape> none;
        return number == 0 ? none : in_.shapes[number - 1];
    }
    [[nodiscard]] bool validShape(uint32_t number) const noexcept { return number <= in_.shapes.size(); }

    /// Where the reader is, to come back there: an object checks its whole part, then reads it again to take it.
    [[nodiscard]] size_t position() const noexcept { return at_; }
    void rewind(size_t position) noexcept { at_ = position; }

    [[nodiscard]] size_t remaining() const noexcept { return failed_ ? 0 : in_.bytes.size() - at_; }
    [[nodiscard]] bool ok() const noexcept { return !failed_; }
    void fail() noexcept { failed_ = true; }
    /// What restoreState returns: Ok, or what is wrong with the state.
    [[nodiscard]] Status status() const;

private:
    [[nodiscard]] const std::byte* take(size_t size) noexcept {
        if (failed_ || size > in_.bytes.size() - at_) {
            failed_ = true;
            return nullptr;
        }
        const std::byte* const p = in_.bytes.data() + at_;
        at_ += size;
        return p;
    }

    const SavedState& in_;
    size_t at_ = 0;
    bool failed_ = false;
    bool otherFormat_ = false;
};

} // namespace cyphys
