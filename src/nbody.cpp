// Isolated Newtonian point masses. Length, mass and time units satisfy G = 1.
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Vec = std::array<double, 3>;
struct Body {
    double mass;
    Vec x, v, a;
};
using System = std::vector<Body>;

double norm2(const Vec& v) {
    return v[0]*v[0] + v[1]*v[1] + v[2]*v[2];
}
Vec delta(const Vec& a, const Vec& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}

System read_bodies(const char* path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open input file");
    System bodies;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream row(line.substr(0, line.find('#')));
        row >> std::ws;
        if (row.eof()) continue;
        Body b{};
        std::string extra;
        if (!(row >> b.mass >> b.x[0] >> b.x[1] >> b.x[2]
                  >> b.v[0] >> b.v[1] >> b.v[2]) || row >> extra ||
            !(b.mass > 0) || !std::isfinite(b.mass + norm2(b.x) + norm2(b.v)))
            throw std::runtime_error("Expected positive mass and six finite components");
        bodies.push_back(b);
    }
    if (bodies.size() < 2) throw std::runtime_error("Need at least two bodies");
    return bodies;
}

void accelerations(System& bodies, double eps2) {
    // Every thread owns the acceleration of one target at a time.
    // The accumulation order for a given target is independent of thread count.
    int invalid = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(|:invalid)
#endif
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        Vec a{};
        for (std::size_t j = 0; j < bodies.size(); ++j) {
            if (i == j) continue;
            const auto dx = delta(bodies[j].x, bodies[i].x);
            const double q = norm2(dx) + eps2;
            if (!(q > 0) || !std::isfinite(q)) { invalid = 1; continue; }
            const double factor = bodies[j].mass / q / std::sqrt(q);
            for (int k = 0; k < 3; ++k) a[k] += factor * dx[k];
        }
        if (!std::isfinite(norm2(a))) invalid = 1;
        bodies[i].a = a;
    }
    if (invalid) throw std::runtime_error("Coincident unsoftened bodies or invalid force");
}

void step(System& bodies, double dt, double eps2) {
    for (auto& b : bodies) {
        for (int k = 0; k < 3; ++k) {
            b.v[k] += 0.5 * dt * b.a[k];
            b.x[k] += dt * b.v[k];
        }
    }
    accelerations(bodies, eps2);
    for (auto& b : bodies)
        for (int k = 0; k < 3; ++k) b.v[k] += 0.5 * dt * b.a[k];
}

void write_sample(const System& bodies, double time, double eps2) {
    double energy = 0;
    Vec p{}, angular{};
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        const auto& b = bodies[i];
        energy += 0.5 * b.mass * norm2(b.v);
        for (std::size_t j = 0; j < i; ++j)
            energy -= b.mass * bodies[j].mass /
                      std::sqrt(norm2(delta(b.x, bodies[j].x)) + eps2);
        for (int k = 0; k < 3; ++k) {
            p[k] += b.mass * b.v[k];
            int u = (k+1)%3, v = (k+2)%3;
            angular[k] += b.mass * (b.x[u]*b.v[v] - b.x[v]*b.v[u]);
        }
    }
    if (!std::isfinite(energy) || !std::isfinite(norm2(p)+norm2(angular)))
        throw std::runtime_error("Non-finite diagnostic");
    for (std::size_t i = 0; i < bodies.size(); ++i) {
        const auto& b = bodies[i];
        std::cout << time << ',' << i << ',' << energy;
        for (auto vec : {p, angular, b.x, b.v})
            for (double value : vec) std::cout << ',' << value;
        std::cout << '\n';
    }
}

double number(const std::string& input) {
    std::size_t pos;
    double x = std::stod(input, &pos);
    if (pos != input.size() || !std::isfinite(x)) throw std::invalid_argument("Invalid number");
    return x;
}
int positive_integer(const std::string& input) {
    std::size_t pos;
    int x = std::stoi(input, &pos);
    if (pos != input.size() || x <= 0) throw std::invalid_argument("Expected a positive integer");
    return x;
}

int main(int argc, char** argv) try {
    if (argc != 6) throw std::invalid_argument("Usage: nbody file dt steps epsilon stride");
    auto bodies = read_bodies(argv[1]);
    const double dt = number(argv[2]), eps = number(argv[4]);
    const int steps = positive_integer(argv[3]), stride = positive_integer(argv[5]);
    if (dt <= 0 || eps < 0 || !std::isfinite(eps*eps) || !std::isfinite(steps*dt))
        throw std::invalid_argument("Check the time step and softening length");
    accelerations(bodies, eps*eps);
    std::cout << std::setprecision(17)
              << "time,id,energy,px,py,pz,lx,ly,lz,x,y,z,vx,vy,vz\n";
    write_sample(bodies, 0, eps*eps);
    for (long long n = 1; n <= steps; ++n) {
        step(bodies, dt, eps*eps);
        if (n % stride == 0 || n == steps) write_sample(bodies, n*dt, eps*eps);
    }
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
