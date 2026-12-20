// SmogCast dataset exporter (CC425 CCP-1, Phase 1)
// Writes the synthetic input dataset that smogcast.cpp generates internally as
// Excel-friendly CSV files. It reuses smogcast.cpp's own generator functions
// (gen_static, gen_wind, inflow) by including that file, so the values are
// exactly the ones the simulation uses. smogcast.cpp itself is unchanged.
// Build: g++ -O3 -march=native -ffp-contract=off -std=c++17 phase1/export_dataset.cpp -o export_dataset
// Usage: ./export_dataset [tier S|M|L|XL] [member] [outdir]   (default: S 0 data)

#define main smogcast_main
#include "smogcast.cpp"
#undef main

int main(int argc, char** argv) try {
  const std::string tier = argc > 1 ? argv[1] : "S";
  const int member       = argc > 2 ? std::atoi(argv[2]) : 0;
  const std::string od   = argc > 3 ? argv[3] : "data";
  const Grid g = make_grid(tier);
  const int n = g.n;
  const std::size_t NN = std::size_t(n) * n;
  if (std::size_t(HOURS) * NN + 1 > 1048576)
    std::fprintf(stderr, "warning: winds file exceeds Excel's 1,048,576-row limit\n");

  std::vector<double> S(NN), pop(NN), u(NN), v(NN);
  std::vector<int> dist(NN);
  gen_static(n, g.dx, S, pop, dist);

  // cell (i,j): i = x index west->east, j = y index south->north, 0-based; centre in km
  auto xkm = [&](int i) { return (i + 0.5) * g.dx / 1000; };
  {
    FilePtr f = open_file(od + "/emissions_" + tier + ".csv", "w");
    std::fprintf(f.get(), "cell_i,cell_j,x_km,y_km,emission_ug_m3_s\n");
    for (int j = 0; j < n; j++)
      for (int i = 0; i < n; i++)
        std::fprintf(f.get(), "%d,%d,%.4f,%.4f,%.17g\n", i, j, xkm(i), xkm(j), S[std::size_t(j) * n + i]);
  }
  {
    FilePtr f = open_file(od + "/population_" + tier + ".csv", "w");
    std::fprintf(f.get(), "cell_i,cell_j,x_km,y_km,population_per_km2\n");
    for (int j = 0; j < n; j++)
      for (int i = 0; i < n; i++)
        std::fprintf(f.get(), "%d,%d,%.4f,%.4f,%.17g\n", i, j, xkm(i), xkm(j), pop[std::size_t(j) * n + i]);
  }
  {
    FilePtr f = open_file(od + "/districts_" + tier + ".csv", "w");
    std::fprintf(f.get(), "cell_i,cell_j,x_km,y_km,district\n");
    for (int j = 0; j < n; j++)
      for (int i = 0; i < n; i++)
        std::fprintf(f.get(), "%d,%d,%.4f,%.4f,%d\n", i, j, xkm(i), xkm(j), dist[std::size_t(j) * n + i] + 1);
  }
  {
    FilePtr f = open_file(od + "/winds_" + tier + "_member" + std::to_string(member) + ".csv", "w");
    std::fprintf(f.get(), "member,hour,cell_i,cell_j,u_m_s,v_m_s\n");
    for (int h = 0; h < HOURS; h++) {
      gen_wind(n, g.dx, member, h, u, v);
      for (int j = 0; j < n; j++)
        for (int i = 0; i < n; i++) {
          const std::size_t q = std::size_t(j) * n + i;
          std::fprintf(f.get(), "%d,%d,%d,%d,%.17g,%.17g\n", member, h + 1, i, j, u[q], v[q]);
        }
    }
  }
  {
    FilePtr f = open_file(od + "/boundary_inflow_" + tier + ".csv", "w");
    std::fprintf(f.get(), "hour_start,cell_j,y_km,inflow_ug_m3\n");
    for (int h = 0; h < HOURS; h++)
      for (int j = 0; j < n; j++)
        std::fprintf(f.get(), "%d,%d,%.4f,%.17g\n", h, j, xkm(j), inflow(xkm(j), double(h)));
  }
  std::printf("wrote dataset for tier %s (n=%d), winds for member %d, to %s/\n", tier.c_str(), n, member, od.c_str());
  return 0;
} catch (const std::exception& e) {
  std::fprintf(stderr, "error: %s\n", e.what());
  return 1;
}
