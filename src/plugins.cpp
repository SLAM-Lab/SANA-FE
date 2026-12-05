// Copyright (c) 2026 - The University of Texas at Austin
//  This work was produced under contract #2317831 to National Technology and
//  Engineering Solutions of Sandia, LLC which is under contract
//  No. DE-NA0003525 with the U.S. Department of Energy.
//  plugins.cpp
#include <filesystem>
#include <map>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#else
#include <dlfcn.h>
#endif

#include "pipeline.hpp"
#include "plugins.hpp"
#include "print.hpp"

using create_hw = sanafe::PipelineUnit *();
using destroy_hw = void(sanafe::PipelineUnit *);

namespace // anonymous
{
#ifdef _WIN32
inline void *plugin_dlopen(const char *path)
{
    return reinterpret_cast<void *>(LoadLibraryA(path));
}
inline void *plugin_dlsym(void *handle, const char *symbol)
{
    return reinterpret_cast<void *>(
            GetProcAddress(reinterpret_cast<HMODULE>(handle), symbol));
}
inline void plugin_dlclose(void *handle)
{
    FreeLibrary(reinterpret_cast<HMODULE>(handle));
}
[[maybe_unused]] inline std::string plugin_dlerror()
{
    const DWORD err = GetLastError();
    if (err == 0)
    {
        return {};
    }
    LPSTR buf = nullptr;
    const size_t len = FormatMessageA(FORMAT_MESSAGE_ALLOCATE_BUFFER |
                    FORMAT_MESSAGE_FROM_SYSTEM | FORMAT_MESSAGE_IGNORE_INSERTS,
            nullptr, err, MAKELANGID(LANG_NEUTRAL, SUBLANG_DEFAULT),
            reinterpret_cast<LPSTR>(&buf), 0, nullptr);
    std::string msg(buf, len);
    LocalFree(buf);
    return msg;
}
#else
inline void *plugin_dlopen(const char *path)
{
    return dlopen(path, RTLD_LAZY | RTLD_LOCAL);
}
inline void *plugin_dlsym(void *handle, const char *symbol)
{
    return dlsym(handle, symbol);
}
inline void plugin_dlclose(void *handle)
{
    dlclose(handle);
}
[[maybe_unused]] inline std::string plugin_dlerror()
{
    const char *err = dlerror();
    return (err != nullptr) ? std::string(err) : std::string();
}
#endif

// Manage the different plugins and their corresponding factory routines. For
//  now, use a couple of global maps (ignoring any clang lint warnings).
//  Probably not the cleanest or most modern, but it works and should be self-
//  contained in this file.
std::mutex
        plugin_mutex; // NOLINT(cppcoreguidelines-avoid-non-const-global-variables)
std::map<std::string, create_hw *>
        plugin_create_hw; // NOLINT(cppcoreguidelines-avoid-non-const-global-variables)
std::map<std::string, destroy_hw *>
        plugin_destroy_hw; // NOLINT(cppcoreguidelines-avoid-non-const-global-variables)

// Use shared_ptr so each PipelineUnit instance keeps its library alive
//  until after the instance is destroyed
std::unordered_map<std::string, std::shared_ptr<void>>
        plugin_handles; // NOLINT(cppcoreguidelines-avoid-non-const-global-variables)

// Cache plugins using the key format <library_path::model_name>. Note it is
//  possible for two different libraries to be loaded at the same time with
//  models sharing the same name
std::string plugin_cache_key(
        const std::string &model_name, const std::filesystem::path &plugin_path)
{
    return plugin_path.lexically_normal().string() + "::" + model_name;
}
} // anonymous namespace

void sanafe::DlHandleDeleter::operator()(void *handle) const
{
    if (handle != nullptr)
    {
        plugin_dlclose(handle);
    }
}

void sanafe::plugin_init_hw(
        const std::string &model_name, const std::filesystem::path &plugin_path)
{
    const std::string create = "create_" + model_name;

    // Load the plugin library
    INFO("Loading plugin:%s\n", plugin_path.string().c_str());
    void *hw = plugin_dlopen(plugin_path.string().c_str());
    if (hw == nullptr)
    {
        INFO("Error: Couldn't load library %s: %s\n",
                plugin_path.string().c_str(), plugin_dlerror().c_str());
        throw std::runtime_error("Error: Could not load library.\n");
    }
    std::shared_ptr<void> handle(hw, DlHandleDeleter{});

    // Function to create an instance of the PipelineUnit class
    INFO("Loading function: %s\n", create.c_str());
    // NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast)
    auto *create_func =
            reinterpret_cast<create_hw *>(plugin_dlsym(hw, create.c_str()));
    // NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast)
    if (create_func == nullptr)
    {
        // Check before the next lookup, which would overwrite dlerror()
        INFO("Error: Couldn't load symbol %s from %s: %s\n", create.c_str(),
                plugin_path.string().c_str(), plugin_dlerror().c_str());
        throw std::runtime_error("Error: Could not load plugin symbol.\n");
    }

    const std::string destroy = "destroy_" + model_name;
    // NOLINTBEGIN(cppcoreguidelines-pro-type-reinterpret-cast)
    auto *destroy_func =
            reinterpret_cast<destroy_hw *>(plugin_dlsym(hw, destroy.c_str()));
    // NOLINTEND(cppcoreguidelines-pro-type-reinterpret-cast)
    const std::string key = plugin_cache_key(model_name, plugin_path);
    plugin_handles[key] = std::move(handle);
    plugin_create_hw[key] = create_func;
    plugin_destroy_hw[key] = destroy_func;
    INFO("Loaded plugin symbols for %s.\n", model_name.c_str());
}

std::shared_ptr<sanafe::PipelineUnit> sanafe::plugin_get_hw(
        const std::string &model_name, const std::filesystem::path &plugin_path)
{
    if (plugin_path.empty())
    {
        throw std::runtime_error("No plugin path given.");
    }

    TRACE1(PLUGINS, "Getting model:%s\n", model_name.c_str());
    const std::scoped_lock lock(plugin_mutex);
    const std::string key = plugin_cache_key(model_name, plugin_path);
    if (plugin_create_hw.count(key) == 0)
    {
        plugin_init_hw(model_name, plugin_path);
    }

    std::shared_ptr<void> lib_handle = plugin_handles.at(key);
    // NOLINTNEXTLINE(misc-const-correctness): const on a function type is ignored
    destroy_hw *const destroy_func = plugin_destroy_hw.at(key);
    PipelineUnit *raw_unit = plugin_create_hw.at(key)();
    // The deleter keeps the library loaded until the unit is destroyed
    return {raw_unit,
            [lib_handle = std::move(lib_handle), destroy_func](
                    PipelineUnit *unit) {
                if (destroy_func != nullptr)
                {
                    destroy_func(unit);
                }
                else
                {
                    std::default_delete<PipelineUnit>{}(unit);
                }
            }};
}