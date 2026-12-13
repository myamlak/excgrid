// A measurement driver: evaluate the D4 energy of every record in one run, at
// the record's own total charge, with the dispersion library as built.
//
// Usage: d4_variant_energies <variant-label> < records.txt
//
// Input blocks, whitespace separated: "record <name> <charge> <uhf> <nat>"
// followed by nat lines of "Z x y z" in Bohr.  Output: one JSON object per
// line.  This driver is not part of the excgrid library; it exists to produce
// the variant energies record.

#include "excgrid/d4.hpp"
#include "excgrid/geometry.hpp"

#include <cstdio>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    const std::string variant = argc > 1 ? argv[1] : "unknown";
    const auto parameters = excgrid::D4Preset("pbe");
    if (!parameters) {
        std::fprintf(stderr, "unknown method pbe\n");
        return 2;
    }

    std::string tag;
    while (std::cin >> tag) {
        if (tag != "record") {
            std::fprintf(stderr, "expected 'record', got '%s'\n", tag.c_str());
            return 2;
        }
        std::string name;
        double charge = 0.0;
        int uhf = 0;
        int nat = 0;
        if (!(std::cin >> name >> charge >> uhf >> nat) || nat < 1) {
            std::fprintf(stderr, "bad record header\n");
            return 2;
        }

        excgrid::Geometry geometry;
        for (int i = 0; i < nat; ++i) {
            int z = 0;
            double x = 0.0;
            double y = 0.0;
            double zz = 0.0;
            if (!(std::cin >> z >> x >> y >> zz)) {
                std::fprintf(stderr, "bad atom line in %s\n", name.c_str());
                return 2;
            }
            geometry.atoms.push_back({z, {x, y, zz}});
        }

        excgrid::D4Request request;
        request.derivativeOrder = 0;
        request.threeBody = true;
        request.totalCharge = charge;
        const auto result = excgrid::D4Evaluate(geometry, *parameters, request);
        if (!result) {
            std::fprintf(stderr, "evaluation failed for %s\n", name.c_str());
            return 1;
        }
        std::printf("{\"name\": \"%s\", \"variant\": \"%s\", \"energy\": %.17g, "
                    "\"charge\": %.17g, \"uhf\": %d, \"nat\": %d}\n",
                    name.c_str(), variant.c_str(), result->energy, charge, uhf, nat);
    }
    return 0;
}
