// registry.hpp: the ONLY file that lists the available models (PLAN section 2b).
// A config names a model ("type": "kerr_newman"); the apps look it up here,
// call std::visit once at the top, and everything underneath is fully
// templated code.
//
// To add a model: include its header below, append its type to the matching
// variant, and add one line to the matching factory table. Nothing else in the
// core changes.
#pragma once

#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <variant>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"

// ---- Model headers go here (M1 adds kerr_newman.hpp and kn_charge.hpp) ----

namespace halo {

// Placeholder alternative so the variants compile while no model exists (M0).
struct NoModel {};

// ---- Variants of every registered model (append new types here) ----
using SpacetimeVariant = std::variant<NoModel>;
using FieldVariant     = std::variant<NoModel>;

using SpacetimeFactory = std::function<SpacetimeVariant(const nlohmann::json&)>;
using FieldFactory     = std::function<FieldVariant(const nlohmann::json&)>;

// ---- Factory tables: name -> constructor-from-JSON (add one line per model) ----
inline const std::map<std::string, SpacetimeFactory>& spacetime_registry() {
    static const std::map<std::string, SpacetimeFactory> table = {
        // {"kerr_newman", [](const nlohmann::json& j) { return SpacetimeVariant{KerrNewman::from_json(j)}; }},
    };
    return table;
}

inline const std::map<std::string, FieldFactory>& field_registry() {
    static const std::map<std::string, FieldFactory> table = {
        // {"kn_charge", [](const nlohmann::json& j) { return FieldVariant{KNCharge::from_json(j)}; }},
    };
    return table;
}

// Names of all registered models (used by the config validator and the tests).
inline std::vector<std::string> spacetime_names() {
    std::vector<std::string> names;
    for (const auto& [name, factory] : spacetime_registry()) names.push_back(name);
    return names;
}

inline std::vector<std::string> field_names() {
    std::vector<std::string> names;
    for (const auto& [name, factory] : field_registry()) names.push_back(name);
    return names;
}

// Build a spacetime from a config block {"type": "...", ...}. Throws on an
// unknown type, listing the registered names (no silent fallback).
inline SpacetimeVariant make_spacetime(const nlohmann::json& cfg) {
    const std::string type = cfg.at("type").get<std::string>();
    const auto& table = spacetime_registry();
    const auto it = table.find(type);
    if (it == table.end()) {
        std::string known;
        for (const auto& n : spacetime_names()) known += " " + n;
        throw std::runtime_error("unknown spacetime type '" + type + "'; registered:" + known);
    }
    return it->second(cfg);
}

inline FieldVariant make_field(const nlohmann::json& cfg) {
    const std::string type = cfg.at("type").get<std::string>();
    const auto& table = field_registry();
    const auto it = table.find(type);
    if (it == table.end()) {
        std::string known;
        for (const auto& n : field_names()) known += " " + n;
        throw std::runtime_error("unknown field type '" + type + "'; registered:" + known);
    }
    return it->second(cfg);
}

}  // namespace halo
