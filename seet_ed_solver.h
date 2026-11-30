#ifndef SEET_SOLVER_H
#define SEET_SOLVER_H

#include <green/params/params.h>

namespace seet {

  /// Register every parameter the SEET ED impurity solver reads.
  /// Primary names: solver.SECTOR, solver.NEV, solver.NCV (production diag);
  /// prune.NCV (ground-state sector-pruning sweep).
  /// Legacy aliases kept for backward compatibility: arpack.SECTOR, arpack.NEV,
  /// arpack.NCV (map to solver.*); single.NCV (maps to prune.NCV).
  /// single.NEV has been removed.
  void define_parameters(green::params::params& p);

  /// Run the full SEET ED solve described by `p`:
  ///   read model data and frequency grid → diagonalise → compute G and
  ///   optionally Sigma → write OUTPUT_FILE. MPI is NOT initialised here;
  ///   the caller is responsible for MPI_Init/Finalize.
  ///
  /// Returns 0 on success, -1 on an exception caught from the solve.
  int run(green::params::params& p);

}  // namespace seet

#endif  // SEET_SOLVER_H
