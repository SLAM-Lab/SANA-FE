// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
//
// interned_string.hpp
#ifndef INTERNED_STRING_HEADER_INCLUDED_
#define INTERNED_STRING_HEADER_INCLUDED_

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
    // Implicit conversion from strings is intentional
    // cppcheck-suppress noExplicitConstructor
    // NOLINTNEXTLINE(google-explicit-constructor)
    InternedString(const std::string &s)
            : str(intern(s))
    {
    }
    // Implicit conversion from strings is intentional
    // cppcheck-suppress noExplicitConstructor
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
        // Most lookups repeat the previous string (same group / attribute
        //  key for consecutive edges), so create a per-thread cache
        thread_local const std::string *last = nullptr;
        if ((last != nullptr) && (*last == s))
        {
            return last;
        }
        static std::mutex pool_mutex;
        // Note that elements of an unordered_set have stable addresses
        static std::unordered_set<std::string> pool;
        const std::lock_guard<std::mutex> lock(pool_mutex);
        last = &(*pool.insert(s).first);
        return last;
    }

private:
    const std::string *str{nullptr};
    [[nodiscard]] const std::string *get_ptr() const
    {
        return (str != nullptr) ? str : &empty_string();
    }
    static const std::string &empty_string()
    {
        static const std::string value;
        return value;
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
}

#endif
