// io.hpp: CSV writer and self-describing JSON sidecar (PLAN section 2b).
//
// Every CSV gets a sidecar `<file>.csv.json` with: schema_version, the app name, the
// git commit, the column list and the full config. Python reads columns BY NAME, so
// adding a column never breaks an old plot.
#pragma once

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

#include <nlohmann/json.hpp>

#include "halo/concepts.hpp"

#ifndef HALO_GIT_HASH
#define HALO_GIT_HASH "unknown"
#endif

namespace halo {

constexpr int kSchemaVersion = 1;

inline nlohmann::json read_json_file(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open file: " + path);
    return nlohmann::json::parse(in);
}

inline void write_json_file(const std::string& path, const nlohmann::json& j) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot write " + path);
    out << std::setprecision(17) << j.dump(2) << "\n";
}

inline nlohmann::json matrix_to_json(const Mat4<double>& m) {
    nlohmann::json rows = nlohmann::json::array();
    for (int i = 0; i < 4; ++i) {
        nlohmann::json row = nlohmann::json::array();
        for (int j = 0; j < 4; ++j) row.push_back(m(i, j));
        rows.push_back(row);
    }
    return rows;
}

// Writes the sidecar next to csv_path. `extra` is merged in (results, stop reason, ...).
inline void write_sidecar(const std::string& csv_path, const std::string& app,
                          const std::vector<std::string>& columns, const nlohmann::json& config,
                          const nlohmann::json& extra = nlohmann::json::object()) {
    nlohmann::json side = extra;
    side["schema_version"] = kSchemaVersion;
    side["app"] = app;
    side["git_commit"] = HALO_GIT_HASH;
    side["columns"] = columns;
    side["config"] = config;
    write_json_file(csv_path + ".json", side);
}

// Minimal CSV writer: header once, then rows of doubles (17 significant digits).
class CsvWriter {
public:
    CsvWriter(const std::string& path, const std::vector<std::string>& columns)
        : out_(path), n_(columns.size()) {
        if (!out_) throw std::runtime_error("cannot write " + path);
        out_ << std::setprecision(17);
        for (std::size_t k = 0; k < columns.size(); ++k) out_ << columns[k] << (k + 1 < n_ ? "," : "\n");
    }
    void row(const std::vector<double>& values) {
        if (values.size() != n_) throw std::logic_error("CsvWriter: wrong number of columns");
        for (std::size_t k = 0; k < n_; ++k) out_ << values[k] << (k + 1 < n_ ? "," : "\n");
    }

private:
    std::ofstream out_;
    std::size_t n_;
};

}  // namespace halo
