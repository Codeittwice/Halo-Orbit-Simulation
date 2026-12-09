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

// ---- Model headers go here ----
#include "halo/fields/kn_charge.hpp"
#include "halo/fields/kn_dyonic.hpp"
#include "halo/spacetimes/dyonic_kn.hpp"
#include "halo/integrators/dopri5.hpp"
#include "halo/integrators/gauss_legendre.hpp"
#include "halo/integrators/rk4.hpp"
#include "halo/spacetimes/kerr_newman.hpp"

namespace halo {

// ---- Variants of every registered model (append new types here) ----
// The generic tests iterate over these very lists.
using SpacetimeVariant = std::variant<KerrNewman, DyonicKN>;
using FieldVariant     = std::variant<KNCharge, KNDyonic>;
using IntegratorVariant = std::variant<RK4, DOPRI5, GaussLegendre>;

static_assert(Spacetime<KerrNewman> && Spacetime<DyonicKN>);
static_assert(Field<KNCharge> && Field<KNDyonic>);
static_assert(Integrator<RK4> && Integrator<DOPRI5> && Integrator<GaussLegendre>);

using SpacetimeFactory = std::function<SpacetimeVariant(const nlohmann::json&)>;
using FieldFactory     = std::function<FieldVariant(const nlohmann::json&)>;
using IntegratorFactory = std::function<IntegratorVariant(const nlohmann::json&)>;

// ---- Factory tables: name -> constructor-from-JSON (add one line per model) ----
inline const std::map<std::string, SpacetimeFactory>& spacetime_registry() {
    static const std::map<std::string, SpacetimeFactory> table = {
        {"kerr_newman", [](const nlohmann::json& j) { return SpacetimeVariant{KerrNewman::from_json(j)}; }},
        {"dyonic_kn", [](const nlohmann::json& j) { return SpacetimeVariant{DyonicKN::from_json(j)}; }},
    };
    return table;
}

inline const std::map<std::string, FieldFactory>& field_registry() {
    static const std::map<std::string, FieldFactory> table = {
        {"kn_charge", [](const nlohmann::json& j) { return FieldVariant{KNCharge::from_json(j)}; }},
        {"kn_dyonic", [](const nlohmann::json& j) { return FieldVariant{KNDyonic::from_json(j)}; }},
    };
    return table;
}

inline const std::map<std::string, IntegratorFactory>& integrator_registry() {
    static const std::map<std::string, IntegratorFactory> table = {
        {"rk4", [](const nlohmann::json& j) { return IntegratorVariant{RK4::from_json(j)}; }},
        {"dopri5", [](const nlohmann::json& j) { return IntegratorVariant{DOPRI5::from_json(j)}; }},
        {"gauss_legendre",
         [](const nlohmann::json& j) { return IntegratorVariant{GaussLegendre::from_json(j)}; }},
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

inline std::vector<std::string> integrator_names() {
    std::vector<std::string> names;
    for (const auto& [name, factory] : integrator_registry()) names.push_back(name);
    return names;
}

inline IntegratorVariant make_integrator(const nlohmann::json& cfg) {
    const std::string type = cfg.at("type").get<std::string>();
    const auto& table = integrator_registry();
    const auto it = table.find(type);
    if (it == table.end()) {
        std::string known;
        for (const auto& n : integrator_names()) known += " " + n;
        throw std::runtime_error("unknown integrator type '" + type + "'; registered:" + known);
    }
    return it->second(cfg);
}

// A field often needs the same numbers as the spacetime (KN: a and Q). Rather
// than repeat them, the field block inherits every key of the spacetime block
// and overrides with its own. One source of truth for the parameters.
inline nlohmann::json inherit_params(const nlohmann::json& field_cfg,
                                     const nlohmann::json& spacetime_cfg) {
    nlohmann::json merged = spacetime_cfg;
    merged.update(field_cfg);  // field keys (including "type") win
    return merged;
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
