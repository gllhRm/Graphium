#pragma once

#include "project.hpp"

#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace graphium {

std::wstring equation_identifier(std::wstring_view name);

class Equation {
public:
    explicit Equation(std::wstring_view definition, EquationType type = EquationType::explicit_value, double x0 = 0.);
    const std::vector<std::wstring>& parameters() const { return parameters_; }
    EquationType type() const { return type_; }
    double value(double x, std::span<const double> parameters) const;
    // Coordinates are sorted in ascending order. Guesses, when present, correspond to each coordinate.
    std::vector<double> values(std::span<const double> x, std::span<const double> parameters,
                               std::span<const double> guesses = {}) const;

private:
    enum class Operation {
        constant, x, y, parameter, local, negative, logical_not, add, subtract, multiply, divide,
        power, less, greater, less_equal, greater_equal, equal, not_equal, logical_and, logical_or,
        unary_function, binary_function, choose
    };
    struct Node {
        Operation op;
        std::size_t left = 0, right = 0, other = 0, depth = 1;
        double constant = 0;
        double (*unary)(double) = nullptr;
        double (*binary)(double, double) = nullptr;
    };
    struct Parser;
    double evaluate(std::size_t index, double x, double y, std::span<const double> parameters,
                    std::span<const double> locals) const;
    double right_side(double x, double y, std::span<const double> parameters, std::vector<double>& locals) const;

    EquationType type_;
    double x0_;
    std::size_t initial_y_ = 0;
    std::vector<std::wstring> parameters_;
    std::vector<Node> nodes_;
    std::vector<std::size_t> statements_;
};

void validate_equation_settings(const Equation&, std::span<const EquationParameter>);

}
