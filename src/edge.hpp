// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
//
// edge.hpp: Efficiently store per-connection data using two classes:
//   * InternedString: 8-byte handle to a deduplicated string
//   * EdgeAttributes: one flat vector holding both the synapse and dendrite
//      attribute "maps", with inline scalar values
#ifndef COMPACT_HEADER_INCLUDED_
#define COMPACT_HEADER_INCLUDED_

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <mutex>
#include <ostream>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

#include "attribute.hpp"

namespace sanafe
{
class InternedString
{
public:
    InternedString() = default;
    // NOLINTNEXTLINE(google-explicit-constructor)
    InternedString(const std::string &s)
            : str(intern(s))
    {
    }
    // NOLINTNEXTLINE(google-explicit-constructor)
    InternedString(const char *s)
            : str(intern(std::string(s)))
    {
    }
    InternedString &operator=(const std::string &s)
    {
        str = intern(s);
        return *this;
    }
    InternedString &operator=(std::string_view s)
    {
        str = intern(std::string(s));
        return *this;
    }
    InternedString &operator=(const char *s)
    {
        str = intern(std::string(s));
        return *this;
    }

    // NOLINTNEXTLINE(google-explicit-constructor)
    operator const std::string &() const
    {
        return get();
    }
    [[nodiscard]] const std::string &get() const
    {
        return (str != nullptr) ? *str : empty_string();
    }
    [[nodiscard]] const char *c_str() const
    {
        return get().c_str();
    }
    [[nodiscard]] bool empty() const
    {
        return get().empty();
    }
    [[nodiscard]] size_t size() const
    {
        return get().size();
    }

    // Different interned strings have unique addresses and so can be compared
    //  simply by comparing pointers
    bool operator==(const InternedString &rhs) const
    {
        return get_ptr() == rhs.get_ptr();
    }
    bool operator!=(const InternedString &rhs) const
    {
        return !(*this == rhs);
    }
    bool operator==(const std::string &rhs) const
    {
        return get() == rhs;
    }
    bool operator!=(const std::string &rhs) const
    {
        return get() != rhs;
    }
    bool operator==(const char *rhs) const
    {
        return get() == rhs;
    }
    bool operator<(const InternedString &rhs) const
    {
        return get() < rhs.get();
    }

    static const std::string *intern(const std::string &s)
    {
        if (s.empty())
        {
            return nullptr;
        }
        static std::mutex pool_mutex;
        // Note that elements of an unordered_set have stable addresses
        static std::unordered_set<std::string> pool;
        const std::lock_guard<std::mutex> lock(pool_mutex);
        return &(*pool.insert(s).first);
    }

private:
    const std::string *str{nullptr};
    [[nodiscard]] const std::string *get_ptr() const
    {
        return (str != nullptr) ? str : &empty_string();
    }
    static const std::string &empty_string()
    {
        static const std::string empty;
        return empty;
    }
};

inline std::string operator+(const std::string &lhs, const InternedString &rhs)
{
    return lhs + rhs.get();
}
inline std::string operator+(const InternedString &lhs, const std::string &rhs)
{
    return lhs.get() + rhs;
}
inline std::string operator+(const char *lhs, const InternedString &rhs)
{
    return lhs + rhs.get();
}
inline std::ostream &operator<<(std::ostream &os, const InternedString &s)
{
    return os << s.get();
}

class EdgeAttributes
{
public:
    static constexpr uint8_t in_synapse = 1U;
    static constexpr uint8_t in_dendrite = 2U;

    EdgeAttributes() = default;
    EdgeAttributes(const EdgeAttributes &other)
            : entries(other.entries)
    {
        for (Entry &e : entries)
        {
            if (e.type == type_nested)
            {
                e.value.nested = new ModelAttribute(*e.value.nested);
            }
        }
    }
    EdgeAttributes(EdgeAttributes &&other) noexcept
            : entries(std::move(other.entries))
    {
        other.entries.clear();
    }
    EdgeAttributes &operator=(const EdgeAttributes &other)
    {
        if (this != &other)
        {
            EdgeAttributes copy(other);
            *this = std::move(copy);
        }
        return *this;
    }
    EdgeAttributes &operator=(EdgeAttributes &&other) noexcept
    {
        if (this != &other)
        {
            release();
            entries = std::move(other.entries);
            other.entries.clear();
        }
        return *this;
    }
    ~EdgeAttributes()
    {
        release();
    }

    void set(
            uint8_t map_bit, const std::string &key, const ModelAttribute &attr)
    {
        const std::string *k = InternedString::intern(key);
        Entry fresh = make_entry(k, attr);
        // Find the existing entry for this (key, map)
        for (size_t i = 0; i < entries.size(); ++i)
        {
            Entry &e = entries[i];
            if ((e.key != k) || ((e.maps & map_bit) == 0U))
            {
                continue;
            }
            if (e.maps == map_bit)
            {
                // Owned only by this map; overwrite in place
                fresh.maps = map_bit;
                destroy(e);
                e = fresh;
                try_merge(i);
                return;
            }
            // Shared by both maps; split if the value differs
            if (equal(e, fresh))
            {
                destroy(fresh);
                return;
            }
            e.maps &= static_cast<uint8_t>(~map_bit);
            break;
        }
        fresh.maps = map_bit;
        entries.push_back(fresh);
        try_merge(entries.size() - 1UL);
        entries.shrink_to_fit();
    }

    void set_synapse(const std::string &key, const ModelAttribute &attr)
    {
        set(in_synapse, key, attr);
    }
    void set_dendrite(const std::string &key, const ModelAttribute &attr)
    {
        set(in_dendrite, key, attr);
    }

    // Visit every (key, attribute) pair of one logical map, in key order
    template <typename Func> void for_each(uint8_t map_bit, Func &&fn) const
    {
        std::vector<const Entry *> sorted;
        sorted.reserve(entries.size());
        for (const Entry &e : entries)
        {
            if ((e.maps & map_bit) != 0U)
            {
                sorted.push_back(&e);
            }
        }
        if (sorted.size() > 1UL)
        {
            std::sort(sorted.begin(), sorted.end(),
                    [](const Entry *a, const Entry *b) {
                        return *(a->key) < *(b->key);
                    });
        }
        for (const Entry *e : sorted)
        {
            fn(*(e->key), to_attribute(*e));
        }
    }

    [[nodiscard]] std::map<std::string, ModelAttribute> to_map(
            uint8_t map_bit) const
    {
        std::map<std::string, ModelAttribute> m;
        for_each(map_bit,
                [&m](const std::string &key, const ModelAttribute &attr) {
                    m.emplace(key, attr);
                });
        return m;
    }
    [[nodiscard]] std::map<std::string, ModelAttribute> synapse_map() const
    {
        return to_map(in_synapse);
    }
    [[nodiscard]] std::map<std::string, ModelAttribute> dendrite_map() const
    {
        return to_map(in_dendrite);
    }

    [[nodiscard]] size_t count(uint8_t map_bit) const
    {
        size_t n = 0;
        for (const Entry &e : entries)
        {
            n += ((e.maps & map_bit) != 0U) ? 1UL : 0UL;
        }
        return n;
    }

private:
    enum Type : uint8_t
    {
        type_bool,
        type_int,
        type_double,
        type_nested // Contains a nested attribute
    };
    struct Entry
    {
        const std::string *key;
        union
        {
            bool b;
            int i;
            double d;
            ModelAttribute *nested;
        } value;
        Type type;
        uint8_t maps;
        // Per-value forwarding flags of the original ModelAttribute
        bool to_synapse;
        bool to_dendrite;
        bool to_soma;
        bool named; // ModelAttribute::name was set (to the key)
    };
    std::vector<Entry> entries;

    static Entry make_entry(const std::string *k, const ModelAttribute &attr)
    {
        Entry e{};
        e.key = k;
        e.to_synapse = attr.forward_to_synapse;
        e.to_dendrite = attr.forward_to_dendrite;
        e.to_soma = attr.forward_to_soma;
        e.named = attr.name.has_value();
        const bool name_is_key = !attr.name.has_value() || (*attr.name == *k);
        if (name_is_key && std::holds_alternative<bool>(attr.value))
        {
            e.type = type_bool;
            e.value.b = std::get<bool>(attr.value);
        }
        else if (name_is_key && std::holds_alternative<int>(attr.value))
        {
            e.type = type_int;
            e.value.i = std::get<int>(attr.value);
        }
        else if (name_is_key && std::holds_alternative<double>(attr.value))
        {
            e.type = type_double;
            e.value.d = std::get<double>(attr.value);
        }
        else
        {
            e.type = type_nested;
            e.value.nested = new ModelAttribute(attr);
        }
        return e;
    }
    static ModelAttribute to_attribute(const Entry &e)
    {
        if (e.type == type_nested)
        {
            return *e.value.nested;
        }
        ModelAttribute attr;
        if (e.type == type_bool)
        {
            attr.value = e.value.b;
        }
        else if (e.type == type_int)
        {
            attr.value = e.value.i;
        }
        else
        {
            attr.value = e.value.d;
        }
        if (e.named)
        {
            attr.name = *e.key;
        }
        attr.forward_to_synapse = e.to_synapse;
        attr.forward_to_dendrite = e.to_dendrite;
        attr.forward_to_soma = e.to_soma;
        return attr;
    }
    static bool equal(const Entry &a, const Entry &b)
    {
        if ((a.key != b.key) || (a.type != b.type) ||
                (a.to_synapse != b.to_synapse) ||
                (a.to_dendrite != b.to_dendrite) || (a.to_soma != b.to_soma) ||
                (a.named != b.named))
        {
            return false;
        }
        switch (a.type)
        {
        case type_bool:
            return a.value.b == b.value.b;
        case type_int:
            return a.value.i == b.value.i;
        case type_double:
            // Compare bitwise identity to correctly handle NaNs etc
            return std::memcmp(&a.value.d, &b.value.d, sizeof(double)) == 0;
        default:
            return (*a.value.nested == *b.value.nested) &&
                    (a.value.nested->name == b.value.nested->name);
        }
    }
    void try_merge(size_t idx)
    {
        for (size_t j = 0; j < entries.size(); ++j)
        {
            if ((j != idx) && ((entries[j].maps & entries[idx].maps) == 0U) &&
                    equal(entries[j], entries[idx]))
            {
                entries[j].maps |= entries[idx].maps;
                destroy(entries[idx]);
                entries.erase(entries.begin() + static_cast<long>(idx));
                return;
            }
        }
    }
    static void destroy(Entry &e)
    {
        if (e.type == type_nested)
        {
            delete e.value.nested;
            e.value.nested = nullptr;
        }
    }
    void release()
    {
        for (Entry &e : entries)
        {
            destroy(e);
        }
        entries.clear();
    }
};
}

#endif
