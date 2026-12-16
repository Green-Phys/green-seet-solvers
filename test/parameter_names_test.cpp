//
// Catch2 unit test: verify that solver.*/prune.* primary names and their
// legacy arpack.*/single.* aliases all resolve to the same value, and that
// the removed single.NEV knob is gone.
//
#include <string>
#include <vector>

#include <catch2/catch_test_macros.hpp>

#include <green/params/params.h>

#include "seet_ed_solver.h"

namespace {

  /// Build a parsed params object from a list of string arguments.
  /// Mirrors make_params() in solver_check_test.cpp but accepts an arbitrary
  /// argv so individual parameter combinations can be exercised.
  green::params::params parse(std::vector<std::string> args) {
    green::params::params p("parameter_names_test");
    seet::define_parameters(p);
    std::vector<char*> argv;
    argv.reserve(args.size());
    for (auto& s : args) argv.push_back(const_cast<char*>(s.c_str()));
    REQUIRE(p.parse(static_cast<int>(argv.size()), argv.data()));
    return p;
  }

}  // namespace

TEST_CASE("legacy arpack/single names resolve via aliases", "[params]") {
  auto p = parse({"t","--solver.NEV","5","--prune.NCV","11","--INPUT_FILE","x"});
  CHECK(p["solver.NEV"].as<int>() == 5);
  CHECK(p["arpack.NEV"].as<int>() == 5);      // alias resolves
  CHECK(p["prune.NCV"].as<int>() == 11);
  CHECK(p["single.NCV"].as<int>() == 11);     // alias resolves

  auto q = parse({"t","--arpack.NEV","7","--single.NCV","9","--INPUT_FILE","x"});
  CHECK(q["solver.NEV"].as<int>() == 7);      // legacy -> new
  CHECK(q["prune.NCV"].as<int>() == 9);
}

TEST_CASE("single.NEV is removed", "[params]") {
  auto p = parse({"t","--INPUT_FILE","x"});
  CHECK_THROWS_AS(p["single.NEV"], green::params::params_notfound_error);
}

TEST_CASE("storage.ORBITAL_NUMBER is still accepted but ignored", "[params]") {
  // Kept for backward compatibility: old input decks pass it; it must parse,
  // even though ed_solver no longer reads it.
  auto p = parse({"t","--storage.ORBITAL_NUMBER","2","--INPUT_FILE","x"});
  CHECK(p["storage.ORBITAL_NUMBER"].as<int>() == 2);
}

TEST_CASE("storage.MAX_DIM and storage.MAX_SIZE are still accepted but ignored", "[params]") {
  // Kept for backward compatibility: old input decks pass them; they must parse,
  // even though ed_solver no longer reads them.
  auto p = parse({"t","--storage.MAX_DIM","64","--storage.MAX_SIZE","4096","--INPUT_FILE","x"});
  CHECK(p["storage.MAX_DIM"].as<std::size_t>() == 64);
  CHECK(p["storage.MAX_SIZE"].as<std::size_t>() == 4096);
}

TEST_CASE("new and legacy alias together: last wins", "[params]") {
  auto p = parse({"t","--solver.NEV","5","--arpack.NEV","7","--INPUT_FILE","x"});
  CHECK(p["solver.NEV"].as<int>() == 7);
}
