//
// SEET ED impurity solver core (alpscore-free). The interface in
// seet_ed_solver.h hides everything below from main()/tests.
//
#include "seet_ed_solver.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include <green/h5pp/archive.h>

#include <edlib/Hamiltonian.h>
#include <edlib/Mesh.h>
#include <edlib/MeshFactory.h>
#include <edlib/Parameters.h>
#include <edlib/SingleImpurityAndersonModel.h>
#include <edlib/SpinResolvedStorage.h>
#include <edlib/GreensFunction.h>

#include "sparse_matsubara.h"

#ifdef USE_MPI
#include <mpi.h>
#endif

namespace seet {

  namespace {

    using HType = edlib::SRSSIAMHamiltonian;
    using SparseGF = edlib::GreensFunction<HType, sparse_matsubara_mesh>;
    using RealGF   = edlib::GreensFunction<HType, edlib::RealFreqMesh>;
    using SiamModelData = edlib::SingleImpurityAndersonModel<double>::ModelData;

    template <typename Prec>
    using MatrixX = Eigen::Matrix<Prec, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    using MatrixXcd = MatrixX<std::complex<double>>;

    edlib::Parameters make_edlib_parameters(const green::params::params& p) {
      edlib::Parameters out;
      out.nsites                      = p["NSITES"].as<int>();
      out.nspins                      = p["NSPINS"].as<int>();
      out.arpack_sector               = p["solver.SECTOR"].as<bool>();
      out.arpack_nev                  = p["solver.NEV"].as<int>();
      out.arpack_ncv                  = p["solver.NCV"].as<int>();
      out.eigenvalues_only            = p["storage.EIGENVALUES_ONLY"].as<bool>();
      out.lanc_nomega                 = p["lanc.NOMEGA"].as<int>();
      out.lanc_emin                   = p["lanc.EMIN"].as<double>();
      out.lanc_emax                   = p["lanc.EMAX"].as<double>();
      out.lanc_nlanc                  = p["lanc.NLANC"].as<int>();
      out.lanc_beta                   = p["lanc.BETA"].as<double>();
      out.lanc_boltzmann_cutoff       = p["lanc.BOLTZMANN_CUTOFF"].as<double>();
      out.siam_norbitals              = p["siam.NORBITALS"].as<int>();
      return out;
    }

    std::vector<std::size_t> dataset_shape(green::h5pp::archive& ar, const std::string& path) {
      return green::h5pp::dataset_shape(ar.file_id(), path);
    }

    template <typename T>
    std::vector<std::vector<T>> read_2d(green::h5pp::archive& ar, const std::string& path) {
      auto shape = dataset_shape(ar, path);
      if (shape.size() != 2) {
        throw std::runtime_error("Expected 2-D dataset at " + path);
      }
      std::vector<T> flat;
      ar[path] >> flat;
      if (flat.size() != shape[0] * shape[1]) {
        throw std::runtime_error("Inconsistent flat size for " + path);
      }
      std::vector<std::vector<T>> out(shape[0], std::vector<T>(shape[1]));
      for (std::size_t i = 0; i < shape[0]; ++i) {
        std::copy(flat.begin() + i * shape[1],
                  flat.begin() + (i + 1) * shape[1],
                  out[i].begin());
      }
      return out;
    }

    template <typename T>
    edlib::Gf<T, 6> read_6d_into_gf(green::h5pp::archive& ar, const std::string& path) {
      auto shape = dataset_shape(ar, path);
      if (shape.size() != 6) {
        throw std::runtime_error("Expected 6-D dataset at " + path);
      }
      std::array<int, 6> ishape{};
      std::size_t total = 1;
      for (int d = 0; d < 6; ++d) {
        ishape[d] = static_cast<int>(shape[d]);
        total    *= shape[d];
      }
      std::vector<T> flat;
      ar[path] >> flat;
      if (flat.size() != total) {
        throw std::runtime_error("Inconsistent flat size for " + path);
      }
      edlib::Gf<T, 6> g(ishape);
      std::copy(flat.begin(), flat.end(), g.data().begin());
      return g;
    }

    SiamModelData read_model_data(green::params::params& p) {
      const int Ns = p["NSITES"].as<int>();
      const int ml = p["siam.NORBITALS"].as<int>();
      const int ms = p["NSPINS"].as<int>();
      if (ml > Ns) {
        throw std::invalid_argument("SIAM: siam.NORBITALS exceeds NSITES");
      }
      if (ms != 2) {
        throw std::invalid_argument("SIAM: NSPINS must be 2");
      }

      SiamModelData b;
      b.Vk.assign(ml, std::vector<std::vector<double>>());
      b.H0.assign(ml, std::vector<std::vector<double>>(ml, std::vector<double>(ms, 0.0)));

      const std::string input = p["INPUT_FILE"].as<std::string>();
      green::h5pp::archive ar(input, "r");

      b.Epsk = read_2d<double>(ar, "Bath/Epsk/values");
      if (static_cast<int>(b.Epsk.size()) != Ns - ml) {
        throw std::invalid_argument(
            "SIAM: bath levels + impurity orbitals != NSITES");
      }

      for (int im = 0; im < ml; ++im) {
        std::stringstream s;
        s << "Bath/Vk_" << im << "/values";
        b.Vk[im] = read_2d<double>(ar, s.str());
        s.str("");
        s << "H0_" << im << "/values";
        b.H0[im] = read_2d<double>(ar, s.str());
      }

      double mu = 0.0;
      ar["mu"] >> mu;
      b.mu = mu;

      b.U = read_6d_into_gf<double>(ar, "interaction/values");
      if (b.U.shape(2) != ml) {
        throw std::invalid_argument("SIAM: U shape mismatch");
      }

      ar.close();
      return b;
    }

    std::vector<std::array<int, 2>> read_orbital_pairs(green::params::params& p) {
      std::vector<std::array<int, 2>> out;
      const std::string input = p["INPUT_FILE"].as<std::string>();
      green::h5pp::archive ar(input, "r");
      if (ar.is_data("/GreensFunction_orbitals/values")) {
        auto shape = dataset_shape(ar, "/GreensFunction_orbitals/values");
        if (shape.size() == 2 && shape[1] == 2) {
          std::vector<int> flat;
          ar["/GreensFunction_orbitals/values"] >> flat;
          for (std::size_t i = 0; i < shape[0]; ++i) {
            out.push_back({flat[2 * i], flat[2 * i + 1]});
          }
        }
      }
      ar.close();
      return out;
    }

    void save_eigen_pairs(green::h5pp::archive& ar, const HType& ham, const std::string& path) {
      const auto& eps = ham.eigenpairs();
      ar[path + "/eigenvalues/N"] << static_cast<int>(eps.size());
      std::vector<double> values;
      int i = 0;
      for (const auto& e : eps) {
        values.push_back(e.eigenvalue());
        ar[path + "/eigenvalues/sectors/" + std::to_string(i) + "/nup"]   << e.sector().nup();
        ar[path + "/eigenvalues/sectors/" + std::to_string(i) + "/ndown"] << e.sector().ndown();
        ar[path + "/eigenvalues/sectors/" + std::to_string(i) + "/size"]  << static_cast<int>(e.sector().size());
        ++i;
      }
      ar[path + "/eigenvalues/data"] << values;
    }

    void save_gf(green::h5pp::archive& ar, const std::string& base,
                 const edlib::GF3& g,
                 const std::vector<double>& mesh_points) {
      const int nw = g.shape(0);
      const int n2 = g.shape(1);
      const int n3 = g.shape(2);
      std::vector<double> flat(2 * std::size_t(nw) * n2 * n3);
      for (int iw = 0; iw < nw; ++iw) {
        for (int i = 0; i < n2; ++i) {
          for (int is = 0; is < n3; ++is) {
            const auto v = g(iw, i, is);
            const std::size_t off = ((std::size_t(iw) * n2 + i) * n3 + is) * 2;
            flat[off]     = v.real();
            flat[off + 1] = v.imag();
          }
        }
      }
      ar[base + "/data"] << flat;
      ar[base + "/mesh/1/points"] << mesh_points;
      ar[base + "/mesh/1/N"]      << nw;
      ar[base + "/mesh/2/N"]      << n2;
      ar[base + "/mesh/3/N"]      << n3;
    }

    void write_text_dump(const std::string& filename, const edlib::GF3& g,
                         const std::vector<double>& mesh_points) {
      std::ofstream f(filename);
      f << std::setprecision(14);
      const int nw = g.shape(0);
      for (int iw = 0; iw < nw; ++iw) {
        f << mesh_points[iw];
        for (int i = 0; i < g.shape(1); ++i) {
          for (int is = 0; is < g.shape(2); ++is) {
            const auto v = g(iw, i, is);
            f << " " << v.real() << " " << v.imag();
          }
        }
        f << "\n";
      }
    }

    void prune_sectors(green::params::params& p, HType& ham,
                       const SiamModelData& model_data) {
      edlib::Parameters p2 = make_edlib_parameters(p);
      p2.arpack_nev        = 1;
      p2.arpack_ncv        = p["prune.NCV"].as<int>();
      p2.eigenvalues_only  = true;
      p2.arpack_sector     = false;

#ifdef USE_MPI
      HType ham2(p2, model_data, MPI_COMM_WORLD);
#else
      HType ham2(p2, model_data);
#endif
      ham2.diag();

      const auto& gs   = *ham2.eigenpairs().begin();
      const double beta = p["lanc.BETA"].as<double>();
      const double cutoff = p["lanc.BOLTZMANN_CUTOFF"].as<double>();
      std::queue<edlib::SzSymmetry::Sector> survivors;
      for (const auto& ep : ham2.eigenpairs()) {
        if (std::exp(-(ep.eigenvalue() - gs.eigenvalue()) * beta) > cutoff) {
          survivors.push(ep.sector());
        }
      }
      ham.model().symmetry().sectors() = survivors;
#ifdef USE_MPI
      MPI_Barrier(MPI_COMM_WORLD);
#endif
    }

    void compute_and_save_selfenergy(green::params::params& p,
                                     green::h5pp::archive& ar,
                                     const edlib::GF3& G_ij,
                                     const std::vector<double>& wn) {
      const std::string input = p["INPUT_FILE"].as<std::string>();
      green::h5pp::archive in(input, "r");

      auto g0_shape = dataset_shape(in, "G0_imp/data");
      if (g0_shape.size() != 4) {
        throw std::runtime_error("G0_imp/data must be 4-D [nw, ns, nio, 2*nio]");
      }
      std::vector<double> G0_flat;
      in["G0_imp/data"] >> G0_flat;
      in.close();

      const std::size_t nw  = g0_shape[0];
      const std::size_t ns  = g0_shape[1];
      const std::size_t nio = g0_shape[2];
      if (g0_shape[3] != 2 * nio) {
        throw std::runtime_error("G0_imp inner-most axis must be 2*nio (re/im)");
      }

      auto G0_at = [&](std::size_t iw, std::size_t is, std::size_t io, std::size_t jor) -> double& {
        return G0_flat[((iw * ns + is) * nio + io) * (2 * nio) + jor];
      };

      std::vector<double> Sigma_flat(G0_flat.size(), 0.0);
      auto Sigma_at = [&](std::size_t iw, std::size_t is, std::size_t io, std::size_t jor) -> double& {
        return Sigma_flat[((iw * ns + is) * nio + io) * (2 * nio) + jor];
      };

      for (std::size_t iw = 0; iw < nw; ++iw) {
        for (std::size_t is = 0; is < ns; ++is) {
          MatrixXcd G0(nio, nio);
          MatrixXcd G (nio, nio);
          for (std::size_t io = 0; io < nio; ++io) {
            for (std::size_t jo = 0, jor = 0; jo < nio; ++jo, jor += 2) {
              G0(io, jo) = std::complex<double>(G0_at(iw, is, io, jor), G0_at(iw, is, io, jor + 1));
              G (io, jo) = G_ij(static_cast<int>(iw), static_cast<int>(io * nio + jo), static_cast<int>(is));
            }
          }
          MatrixXcd Sigma = G0.inverse().eval() - G.inverse().eval();
          for (std::size_t io = 0; io < nio; ++io) {
            for (std::size_t jo = 0, jor = 0; jo < nio; ++jo, jor += 2) {
              Sigma_at(iw, is, io, jor)     = Sigma(io, jo).real();
              Sigma_at(iw, is, io, jor + 1) = Sigma(io, jo).imag();
            }
          }
        }
      }

      std::vector<double> Sigma_inf(ns * nio * nio, 0.0);
      auto Sinf = [&](std::size_t is, std::size_t io, std::size_t jo) -> double& {
        return Sigma_inf[(is * nio + io) * nio + jo];
      };

      MatrixXcd A(3, 3);
      MatrixXcd B(3, 1);
      const std::complex<double> iwn (0.0, -1.0 / wn[nw - 1]);
      const std::complex<double> iwn1(0.0, -1.0 / wn[nw - 2]);
      const std::complex<double> iwn2(0.0, -1.0 / wn[nw - 3]);
      for (std::size_t is = 0; is < ns; ++is) {
        for (std::size_t io = 0; io < nio; ++io) {
          for (std::size_t jo = 0, jor = 0; jo < nio; ++jo, jor += 2) {
            A << 1.0, iwn,  iwn  * iwn,
                 1.0, iwn1, iwn1 * iwn1,
                 1.0, iwn2, iwn2 * iwn2;
            B(0, 0) = std::complex<double>(Sigma_at(nw - 1, is, io, jor), Sigma_at(nw - 1, is, io, jor + 1));
            B(1, 0) = std::complex<double>(Sigma_at(nw - 2, is, io, jor), Sigma_at(nw - 2, is, io, jor + 1));
            B(2, 0) = std::complex<double>(Sigma_at(nw - 3, is, io, jor), Sigma_at(nw - 3, is, io, jor + 1));
            MatrixXcd X = A.colPivHouseholderQr().solve(B).eval();
            Sinf(is, io, jo) = X(0, 0).real();
            for (std::size_t iw = 0; iw < nw; ++iw) {
              Sigma_at(iw, is, io, jor) -= Sinf(is, io, jo);
            }
          }
        }
      }

      ar["results/Sigma_ij/data"] << Sigma_flat;
      ar["results/Sigma_ij/shape"] << std::vector<std::size_t>(g0_shape.begin(), g0_shape.end());
      ar["results/Sigma_inf_ij/data"]  << Sigma_inf;
      ar["results/Sigma_inf_ij/shape"] << std::vector<std::size_t>{ns, nio, nio};
    }

  }  // namespace

  void define_parameters(green::params::params& p) {
    // ED-core knobs (formerly defined by EDLib::define_parameters)
    p.define<int>("NSITES",                 "Total number of orbitals (impurity + bath).", 4);
    p.define<int>("NSPINS",                 "Number of electron spins.", 2);
    p.define<std::string>("INPUT_FILE",     "HDF5 file with SIAM model data.", std::string("input.h5"));
    p.define<std::string>("OUTPUT_FILE",    "HDF5 file to write results into.", std::string("sim.h5"));

    p.define<bool>("solver.SECTOR,arpack.SECTOR",
      "If true, skip the automatic sector-pruning sweep and diagonalize ALL "
      "symmetry sectors (no sector list is read from INPUT_FILE). If false "
      "(default), the pruning sweep selects which sectors survive the Boltzmann "
      "cutoff. [alias: arpack.SECTOR]", false);
    p.define<int>("solver.NEV,arpack.NEV",
      "Production diag: number of lowest eigenpairs (with eigenvectors) to compute "
      "per surviving sector; feeds the Green's function. Default 2, >=1. [alias: arpack.NEV]", 2);
    p.define<int>("solver.NCV,arpack.NCV",
      "Production diag: Krylov subspace size (Arnoldi/Lanczos vectors). Must exceed "
      "solver.NEV; larger = more robust, more memory. 0 = auto (2*NEV+3). [alias: arpack.NCV]", 0);

    // Accepted for backward compatibility but ignored: these bound the CRS/SOCRS
    // storages only; the SpinResolvedStorage used here sizes itself from the sector.
    p.define<std::size_t>("storage.MAX_DIM",  "Deprecated/ignored (kept for backward compatibility).", std::size_t(5000));
    p.define<std::size_t>("storage.MAX_SIZE", "Deprecated/ignored (kept for backward compatibility).", std::size_t(70000));
    p.define<bool>       ("storage.EIGENVALUES_ONLY", "Skip eigenvectors.", false);
    // Accepted for backward compatibility but ignored: the storage sizes itself
    // from NSITES/siam.NORBITALS, so this knob has no effect.
    p.define<int>        ("storage.ORBITAL_NUMBER",   "Deprecated/ignored (kept for backward compatibility).", 1);

    p.define<int>   ("lanc.NOMEGA",            "Number of frequency points.", 32);
    p.define<double>("lanc.EMIN",              "Real-frequency lower bound.", -3.0);
    p.define<double>("lanc.EMAX",              "Real-frequency upper bound.",  3.0);
    p.define<int>   ("lanc.NLANC",             "Lanczos iterations for spectral functions.", 100);
    p.define<double>("lanc.BETA",              "Inverse temperature.", 10.0);
    p.define<double>("lanc.BOLTZMANN_CUTOFF",  "Boltzmann factor cutoff.", 1e-12);

    p.define<int>("siam.NORBITALS",            "Number of impurity orbitals.", 1);

    p.define<int>("prune.NCV,single.NCV",
      "Pruning sweep: Krylov subspace size for the NEV=1 ground-state solve run over "
      "EVERY symmetry sector to pick survivors (Boltzmann cutoff). Large sectors need "
      "a larger value to converge. 0 = auto (2*NEV+3). [alias: single.NCV]", 7);

    p.define<bool>("COMPUTE_SIGMA", "Compute Self-energy.", true);
    p.define<bool>("REAL_FREQ",     "Compute on real frequency grid.", false);
    p.define<std::string>("FREQ_FILE", "HDF5 file with sparse Matsubara index grid.", std::string("1e5_112.hdf5"));
    p.define<std::string>("FREQ_PATH", "Path inside FREQ_FILE to the index grid.", std::string("fermi/wsample"));
  }

  int run(green::params::params& p) {
#ifdef USE_MPI
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
    try {
      SiamModelData model_data = read_model_data(p);
      auto orbital_pairs       = read_orbital_pairs(p);

      edlib::Parameters edp = make_edlib_parameters(p);

#ifdef USE_MPI
      HType ham(edp, model_data, MPI_COMM_WORLD);
#else
      HType ham(edp, model_data);
#endif

      if (!edp.arpack_sector) {
        edp.arpack_sector = true;
        prune_sectors(p, ham, model_data);
      }

      ham.diag();

      green::h5pp::archive out;
#ifdef USE_MPI
      if (!rank)
#endif
        out.open(p["OUTPUT_FILE"].as<std::string>(), "w");

#ifdef USE_MPI
      if (!rank) {
#endif
        save_eigen_pairs(out, ham, "results");
#ifdef USE_MPI
      }
#endif

      auto fmesh = SparseMeshFactory::createMesh(p, edlib::Statistics::Fermionic);
      SparseGF greens(edp, ham, fmesh, orbital_pairs);
      greens.compute();

#ifdef USE_MPI
      if (!rank) {
#endif
        const auto mesh_points = fmesh.points();
        if (greens.G().shape(1) > 0) {
          save_gf(out, "results/G_omega", greens.G(), mesh_points);
          write_text_dump("G_omega", greens.G(), mesh_points);
        }
        if (greens.G_ij().shape(1) > 0) {
          save_gf(out, "results/G_ij_omega", greens.G_ij(), mesh_points);
          write_text_dump("G_ij_omega", greens.G_ij(), mesh_points);
        }
#ifdef USE_MPI
      }
#endif

      if (p["REAL_FREQ"].as<bool>()) {
        edlib::RealFreqMesh rmesh(edp.lanc_emin, edp.lanc_emax, edp.lanc_nomega);
        RealGF greens_r(edp, ham, rmesh, orbital_pairs);
        greens_r.compute();
#ifdef USE_MPI
        if (!rank) {
#endif
          const auto rpoints = rmesh.points();
          if (greens_r.G().shape(1) > 0) {
            save_gf(out, "results/G_omega_r", greens_r.G(), rpoints);
          }
          if (greens_r.G_ij().shape(1) > 0) {
            save_gf(out, "results/G_ij_omega_r", greens_r.G_ij(), rpoints);
          }
#ifdef USE_MPI
        }
#endif
      }

      if (p["COMPUTE_SIGMA"].as<bool>()) {
#ifdef USE_MPI
        if (!rank) {
#endif
          compute_and_save_selfenergy(p, out, greens.G_ij(), fmesh.points());
#ifdef USE_MPI
        }
#endif
      }

#ifdef USE_MPI
      if (!rank)
#endif
        out.close();
    } catch (std::exception& e) {
#ifdef USE_MPI
      if (!rank) std::cerr << e.what() << std::endl;
      MPI_Abort(MPI_COMM_WORLD, -1);
#else
      std::cerr << e.what() << std::endl;
      return -1;
#endif
    }
    return 0;
  }

}  // namespace seet
