// CLI probe for the interval-tier remainder API.
//
// Point mode:
//   xc-remainder-probe <functional> [topOrder densityFloor pieces rungs method segments maxSegments]
// reads "rho sigma a b gradNorm [y1Density y1Gradient y2Density y2Gradient radius]"
// lines on stdin and prints
// "<lower> <route> <reason> <segments> <upper> <c2>" per line.
// (method 0 centred, 1 path jet)
//
// Grid mode:
//   xc-remainder-probe grid <level>
// reads "Z x y z" atom lines (Bohr) on stdin, builds the named shipped grid level
// (1 legacy, 2 fine, 3 fine-pruned), prints its build record and then one
// "x y z weight atomIndex" line per used point after a "POINTS" line.
//
// Version mode:
//   xc-remainder-probe version
// prints the interval-tier version string.

#include "excgrid/grid.hpp"
#include "excgrid/grid_level.hpp"
#include "excgrid/xc_remainder.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

int RunGridMode(int levelId, bool customParams, std::size_t radialPoints,
                std::size_t angularPoints) {
    excgrid::Geometry geometry;
    int atomicNumber = 0;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    while (std::scanf("%d %lf %lf %lf", &atomicNumber, &x, &y, &z) == 4)
    {
        geometry.atoms.push_back({atomicNumber, {x, y, z}});
    }
    if (geometry.atoms.empty())
    {
        std::fprintf(stderr, "grid: no atoms on stdin\n");
        return 2;
    }
    excgrid::Result<excgrid::BlockGrid> built = std::unexpected(excgrid::ErrorCode::kInvalidArgument);
    if (customParams)
    {
        excgrid::GridParams params;
        params.radialPoints = radialPoints;
        params.angularPoints = angularPoints;
        built = excgrid::BlockGrid::Create(geometry, params);
    } else
    {
        excgrid::GridLevelDefinition definition = excgrid::kFinePrunedGridLevelDefinition;
        if (levelId == 1)
        {
            definition = excgrid::kLegacyGridLevelDefinition;
        } else if (levelId == 2)
        {
            definition = excgrid::kFineGridLevelDefinition;
        } else if (levelId != 3)
        {
            std::fprintf(stderr, "grid: unknown level %d\n", levelId);
            return 2;
        }
        const std::array<excgrid::GridLevelDefinition, 1> definitions{definition};
        std::vector<excgrid::AtomGridLevel> assignments;
        assignments.reserve(geometry.atoms.size());
        for (std::size_t i = 0; i < geometry.atoms.size(); ++i)
        {
            assignments.push_back({i, definition.id});
        }
        const excgrid::GridLevelSet levels{definitions, assignments};
        built = excgrid::BlockGrid::Create(geometry, excgrid::GridParams{}, levels);
    }
    if (!built)
    {
        std::fprintf(stderr, "grid: build failed (%d)\n", static_cast<int>(built.error()));
        return 1;
    }
    const excgrid::BlockGrid& grid = *built;
    const excgrid::GridBuildRecord& record = grid.BuildRecord();
    std::printf("RECORD %zu %zu %zu %.17g %zu\n", record.totalRawPoints,
                record.totalRetainedPoints, record.blockCount, record.trimWeight,
                record.blockTarget);
    for (const excgrid::AtomGridRecord& atom : record.atoms)
    {
        std::printf("ATOM %zu %u %zu %zu %zu %zu", atom.atomIndex,
                    static_cast<unsigned>(atom.level), atom.radialPoints, atom.angularPoints,
                    atom.rawProductPoints, atom.retainedPoints);
        for (const auto& bin : atom.shellHistogram)
        {
            std::printf(" %zu:%zu", bin.first, bin.second);
        }
        std::printf("\n");
    }
    for (const excgrid::GridLevelScheduleRecord& schedule : record.levelSchedules)
    {
        std::printf("SCHEDULE %u", static_cast<unsigned>(schedule.level));
        for (const excgrid::AngularRegion& region : schedule.regions)
        {
            std::printf(" %.17g:%zu:%u", region.upperRadiusRatio, region.angularPoints,
                        static_cast<unsigned>(region.rowGroup));
        }
        std::printf("\n");
    }
    std::printf("POINTS\n");
    for (const excgrid::Block& block : grid.Blocks())
    {
        for (std::size_t p = 0; p < block.pointCount; ++p)
        {
            std::printf("%.17g %.17g %.17g %.17g %zu\n", block.points[p][0], block.points[p][1],
                        block.points[p][2], block.weights[p], block.atomIndex[p]);
        }
    }
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2)
    {
        std::fprintf(stderr,
                     "usage: xc-remainder-probe <functional> [topOrder densityFloor pieces rungs "
                     "method segments maxSegments]\n"
                     "       xc-remainder-probe grid <level>\n"
                     "       xc-remainder-probe version\n");
        return 1;
    }
    if (std::string(argv[1]) == "version")
    {
        std::printf("%s\n", std::string(excgrid::XcIntervalTierVersion()).c_str());
        return 0;
    }
    if (std::string(argv[1]) == "grid")
    {
        if (argc < 3)
        {
            std::fprintf(stderr, "grid: level argument required\n");
            return 1;
        }
        if (std::string(argv[2]) == "params")
        {
            if (argc < 5)
            {
                std::fprintf(stderr, "grid params: radial and angular counts required\n");
                return 1;
            }
            return RunGridMode(0, true, static_cast<std::size_t>(std::atoi(argv[3])),
                               static_cast<std::size_t>(std::atoi(argv[4])));
        }
        return RunGridMode(std::atoi(argv[2]), false, 0, 0);
    }
    const std::string functional = argv[1];
    excgrid::RemainderBoundOptions options;
    if (argc > 2) options.topOrder = std::atoi(argv[2]);
    if (argc > 3) options.densityFloor = std::atof(argv[3]);
    if (argc > 4) options.fallbackPathPieces = std::atoi(argv[4]);
    if (argc > 5) options.fallbackLadderRungs = std::atoi(argv[5]);
    if (argc > 6) options.method = static_cast<std::uint8_t>(std::atoi(argv[6]));
    if (argc > 7) options.pathSegments = std::atoi(argv[7]);
    if (argc > 8) options.maxPathSegments = std::atoi(argv[8]);
    std::string line;
    while (std::getline(std::cin, line))
    {
        if (line.empty())
        {
            continue;
        }
        std::istringstream stream(line);
        double rho = 0.0, sigma = 0.0, a = 0.0, b = 0.0, g = 0.0;
        if (!(stream >> rho >> sigma >> a >> b >> g))
        {
            std::fprintf(stderr, "bad point line\n");
            return 1;
        }
        excgrid::RemainderDirection direction{a, b, g};
        double y1d = 0.0, y1g = 0.0, y2d = 0.0, y2g = 0.0, radius = 0.0;
        if (stream >> y1d >> y1g >> y2d >> y2g >> radius)
        {
            direction.y1Density = y1d;
            direction.y1Gradient = y1g;
            direction.y2Density = y2d;
            direction.y2Gradient = y2g;
            direction.radius = radius;
        }
        const excgrid::Result<excgrid::RemainderBound> bound =
            excgrid::XcRemainderLowerBound(functional, rho, sigma, direction, options);
        if (!bound)
        {
            std::printf("error %d\n", static_cast<int>(bound.error()));
            continue;
        }
        std::printf("%.17g %u %u %d %.17g %.17g\n", bound->lower,
                    static_cast<unsigned>(bound->route), static_cast<unsigned>(bound->reason),
                    bound->segments, bound->upper, bound->c2);
    }
    return 0;
}
