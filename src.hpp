#ifndef SRC_HPP
#define SRC_HPP

#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "fraction.hpp"

// 如果你不需要使用 matrix 类，请将 IGNORE_MATRIX 改为 0
// #define IGNORE_MATRIX 0
#define IGNORE_MATRIX 0

#if IGNORE_MATRIX

class matrix {
private:

    // m行n列的矩阵，用动态二维数组存储，每个元素是分数类实例
    int m, n;
    fraction **data;

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //       你可以任意修改 matrix 类框架的任何类成员和函数。
    //****************************

public:

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //       你可以任意修改 matrix 类框架的任何类成员和函数。
    //****************************

    // 默认构造函数
    matrix() {
        m = n = 0;
        data = nullptr;
    }

    // TODO: 构造函数，构建 m_*n_ 的矩阵，矩阵元素设为0。
    matrix(int m_, int n_);

    // TODO: 拷贝构造函数，构建与 obj 完全相同的矩阵。
    matrix(const matrix &obj);

    // TODO: 移动拷贝构造函数。
    matrix(matrix &&obj) noexcept;

    // TODO: 析构函数。
    ~matrix();

    // TODO: 重载赋值号。
    matrix &operator=(const matrix &obj);

    // TODO: 重载括号，返回矩阵的第i行(1-based)、第j列(0-based)的元素的引用。如果 i、j 不合法，抛出 matrix_error 错误。
    fraction &operator()(int i, int j);

    // TODO: 重载乘号，返回矩阵乘法 lhs * rhs 的结果。如果 lhs 的列数与 rhs 的行数不相等，抛出 matrix_error 错误。
    friend matrix operator*(const matrix &lhs, const matrix &rhs);

    // TODO: 返回矩阵的转置。若矩阵为空，抛出 matrix_error 错误。
    matrix transposition();

    // TODO: 返回矩阵的行列式。建议用高斯消元实现。若矩阵不是方阵或为空，抛出 matrix_error 错误。
    fraction determination();
};

#endif

class resistive_network {
private:
    // Cross-cancel before multiplication to keep intermediate values small.
    struct rational {
        __int128 num, den;
        static __int128 gcd(__int128 a, __int128 b) {
            if (a < 0) a = -a;
            while (b) {
                const __int128 remainder = a % b;
                a = b;
                b = remainder;
            }
            return a;
        }
        rational(__int128 n = 0, __int128 d = 1) : num(n), den(d) {
            if (den < 0) { num = -num; den = -den; }
            const __int128 divisor = gcd(num, den);
            num /= divisor;
            den /= divisor;
        }
        friend rational operator+(const rational &a, const rational &b) {
            const __int128 g = gcd(a.den, b.den);
            return rational(a.num * (b.den / g) + b.num * (a.den / g),
                            a.den * (b.den / g));
        }
        friend rational operator-(const rational &a, const rational &b) {
            return a + rational(-b.num, b.den);
        }
        friend rational operator*(const rational &a, const rational &b) {
            const __int128 g = gcd(a.num, b.den), h = gcd(b.num, a.den);
            return rational((a.num / g) * (b.num / h),
                            (a.den / h) * (b.den / g));
        }
        friend rational operator/(const rational &a, const rational &b) {
            return a * rational(b.den, b.num);
        }
        rational &operator+=(const rational &b) { return *this = *this + b; }
        rational &operator-=(const rational &b) { return *this = *this - b; }
        rational &operator/=(const rational &b) { return *this = *this / b; }
    };
    struct edge {
        int from, to;
        rational conductance;
    };
    int node_count;
    std::vector<edge> edges;
    std::vector<std::vector<rational>> inverse;
    bool inverse_ready = false;

    static rational exact(const fraction &value) {
        std::ostringstream out;
        out << value;
        const std::string text = out.str();
        const auto slash = text.find('/');
        if (slash == std::string::npos) return rational(std::stoll(text));
        return rational(std::stoll(text.substr(0, slash)),
                        std::stoll(text.substr(slash + 1)));
    }

    static fraction result(const rational &value) {
        return fraction(static_cast<long long>(value.num),
                        static_cast<long long>(value.den));
    }

    void prepare_inverse() {
        if (inverse_ready) return;
        const int size = node_count - 1;
        std::vector<std::vector<rational>> a(
            size, std::vector<rational>(size));
        inverse.assign(size, std::vector<rational>(size));
        for (const auto &e : edges) {
            if (e.from < size) a[e.from][e.from] += e.conductance;
            if (e.to < size) a[e.to][e.to] += e.conductance;
            if (e.from < size && e.to < size) {
                a[e.from][e.to] -= e.conductance;
                a[e.to][e.from] -= e.conductance;
            }
        }
        for (int i = 0; i < size; ++i) inverse[i][i] = rational(1);

        // The grounded Laplacian is positive definite, so pivots are nonzero.
        for (int k = 0; k < size; ++k) {
            const rational pivot = a[k][k];
            for (int j = 0; j < size; ++j) {
                a[k][j] /= pivot;
                inverse[k][j] /= pivot;
            }
            for (int i = 0; i < size; ++i) {
                if (i == k) continue;
                const rational factor = a[i][k];
                if (factor.num == 0) continue;
                for (int j = 0; j < size; ++j) {
                    a[i][j] -= factor * a[k][j];
                    inverse[i][j] -= factor * inverse[k][j];
                }
            }
        }
        inverse_ready = true;
    }

	
	
    /* 以下是建议的类成员框架，你可以选择使用或者自己实现。
    
    // 节点数量 和 接线数量
    int interface_size, connection_size;

    // 邻接矩阵A，电导矩阵C，Laplace矩阵(A^tCA) (具体定义见 reading_materials.pdf)
    matrix adjacency, conduction, laplace;
    
    */ 

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //****************************

public:

    //****************************
	// 注意，请勿私自修改以下函数接口的声明！
    //****************************	

    // TODO: 设置电阻网络。节点数量为interface_size_，接线数量为connection_size_。
    //       对于 1<=i<=connection_size_，从节点from[i-1]到节点to[i-1]有接线，对应电阻为resistance[i-1]。
    //       保证接线使得电阻网络联通，from[i-1] < to[i-1]，resitance[i-1] > 0，均合法。
    resistive_network(int interface_size_, int connection_size_, int from[], int to[], fraction resistance[])
        : node_count(interface_size_) {
        edges.reserve(connection_size_);
        for (int i = 0; i < connection_size_; ++i) {
            edges.push_back({from[i] - 1, to[i] - 1,
                             rational(1) / exact(resistance[i])});
        }
    }

    ~resistive_network() = default;

    // TODO: 返回节点 interface_id1 和 interface_id2 (1-based)之间的等效电阻。
    //       保证 interface_id1 <= interface_id2 均合法。
    fraction get_equivalent_resistance(int interface_id1, int interface_id2) {
        if (interface_id1 == interface_id2) return fraction(0);
        prepare_inverse();
        const int a = interface_id1 - 1, b = interface_id2 - 1;
        rational answer = inverse[a][a];
        if (b != node_count - 1) {
            answer += inverse[b][b] - inverse[a][b] - inverse[b][a];
        }
        return result(answer);
    }

    // TODO: 在给定节点电流I的前提下，返回节点id(1-based)的电压。认为节点interface_size(1-based)的电压为0。
    //       对于 1<=i<=interface_size，节点i(1-based)对应电流为 current[i-1]。
    //       保证 current 使得电阻网络有解，id < interface_size 合法。
    fraction get_voltage(int id, fraction current[]) {
        prepare_inverse();
        rational answer(0);
        for (int j = 0; j < node_count - 1; ++j) {
            answer += inverse[id - 1][j] * exact(current[j]);
        }
        return result(answer);
    }


    // TODO: 在给定节点电压U的前提下，返回电阻网络的功率。
    //       对于 1<=i<=interface_size，节点i (1-based) 对应电压为 voltage[i-1]。
    //       保证 voltage 合法。
    fraction get_power(fraction voltage[]) {
        std::vector<rational> values;
        values.reserve(node_count);
        for (int i = 0; i < node_count; ++i) values.push_back(exact(voltage[i]));
        rational answer(0);
        for (const auto &e : edges) {
            const rational difference = values[e.from] - values[e.to];
            answer += difference * difference * e.conductance;
        }
        return result(answer);
    }
};


#endif //SRC_HPP
