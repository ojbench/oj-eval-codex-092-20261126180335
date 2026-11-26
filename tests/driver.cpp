#include "src.hpp"
#include <iostream>
#include <vector>

int main() {
    int n, m;
    while (std::cin >> n >> m) {
        std::vector<int> from(m), to(m);
        std::vector<fraction> resistance(m), current(n), voltage(n);
        for (int i = 0; i < m; ++i)
            std::cin >> from[i] >> to[i] >> resistance[i];
        for (auto &x : current) std::cin >> x;
        for (auto &x : voltage) std::cin >> x;
        resistive_network network(n, m, from.data(), to.data(), resistance.data());
        std::cout << network.get_power(voltage.data()) << '\n';
        for (int i = 1; i <= n; ++i)
            for (int j = i; j <= n; ++j)
                std::cout << network.get_equivalent_resistance(i, j) << '\n';
        for (int i = 1; i < n; ++i)
            std::cout << network.get_voltage(i, current.data()) << '\n';
    }
}
