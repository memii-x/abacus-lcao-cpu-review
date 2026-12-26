#pragma once

#include "source_base/constants.h"
#include "source_base/libm/libm.h"
#include "source_base/vector3.h"

#include <cstddef>
#include <new>
#include <vector>

namespace module_dm
{
// One worker, one transform and one k range. A collision evicts the old
// values. Always compare all three signed components before using a slot.
template <typename T>
class ImagePhases
{
    struct Slot
    {
        ModuleBase::Vector3<int> image;
        std::size_t offset = 0;
        bool valid = false;
    };
    std::vector<Slot> slots_;
    std::vector<T> phases_;
    const std::vector<ModuleBase::Vector3<double>>& kvec_;
    int first_;
    int width_;

  public:
    ImagePhases(const std::vector<ModuleBase::Vector3<double>>& kvec, int first, int width, std::size_t budget)
        : kvec_(kvec), first_(first), width_(width)
    {
        if (width <= 0 || budget < sizeof(Slot) || std::size_t(width) > (budget-sizeof(Slot))/sizeof(T)) { return; }
        const auto capacity = budget / (sizeof(Slot) + sizeof(T)*std::size_t(width));
        // Bound setup even if there are very few k points. Never scan the
        // atom-pair list to size, populate or validate this cache.
        std::size_t size = 1;
        while (size < 1024 && 2*size <= capacity) { size *= 2; }
        try
        {
            slots_.resize(size);
            // Reserve a stable address range but construct only the rows
            // actually requested. A wide k set may visit very few images.
            phases_.reserve(size*width);
        }
        catch (const std::bad_alloc&)
        {
            slots_.clear();
        }
    }

    bool available() const { return !slots_.empty(); }
    std::size_t stored_values() const { return phases_.size(); }

    // Called only when available(). Values are borrowed until the next lookup.
    const T* get(const ModuleBase::Vector3<int>& image)
    {
        const unsigned hash = unsigned(image.x)*73856093u ^ unsigned(image.y)*19349663u
                              ^ unsigned(image.z)*83492791u;
        const auto index = hash & (slots_.size()-1);
        auto& slot = slots_[index];
        if (!slot.valid)
        {
            slot.offset = phases_.size();
            phases_.resize(slot.offset + width_);
        }
        T* const values = phases_.data() + slot.offset;
        if (slot.valid && slot.image.x == image.x && slot.image.y == image.y && slot.image.z == image.z)
        {
            ++hits;
            return values;
        }
        ++misses;
        const ModuleBase::Vector3<double> r(image.x, image.y, image.z);
        for (int j = 0; j < width_; ++j)
        {
            double sine;
            double cosine;
            ModuleBase::libm::sincos((kvec_[first_+j] * r) * ModuleBase::TWO_PI, &sine, &cosine);
            values[j] = T(cosine, sine);
        }
        slot.image = image;
        slot.valid = true;
        return values;
    }

    std::size_t hits = 0;
    std::size_t misses = 0;
};
} // namespace module_dm
