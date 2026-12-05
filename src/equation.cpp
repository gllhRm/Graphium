#include "equation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <ranges>
#include <stdexcept>

namespace graphium {
namespace {

bool letter(wchar_t c) { return (c >= L'A' && c <= L'Z') || (c >= L'a' && c <= L'z') || c == L'_'; }
bool digit(wchar_t c) { return c >= L'0' && c <= L'9'; }

using Unary = double (*)(double);
using Binary = double (*)(double, double);

const std::map<std::wstring_view, Unary> unary_functions{
    {L"abs", std::fabs}, {L"exp", std::exp}, {L"ln", std::log}, {L"log", std::log10},
    {L"log10", std::log10}, {L"sqrt", std::sqrt}, {L"sqr", [](double x) { return x * x; }},
    {L"sin", std::sin}, {L"cos", std::cos}, {L"tan", std::tan}, {L"asin", std::asin},
    {L"acos", std::acos}, {L"atan", std::atan}, {L"sinh", std::sinh}, {L"cosh", std::cosh},
    {L"tanh", std::tanh}, {L"erf", std::erf}, {L"erfc", std::erfc}, {L"floor", std::floor},
    {L"zdist", [](double x) { return .5 * std::erfc(-x / std::numbers::sqrt2); }},
    {L"ceil", std::ceil}, {L"int", std::trunc}, {L"round", std::round},
    {L"sign", [](double x) { return x == 0 ? 0. : std::copysign(1., x); }},
    {L"logit", [](double x) { return std::log(x / (1 - x)); }}
};
const std::map<std::wstring_view, Binary> binary_functions{
    {L"pow", std::pow}, {L"mod", std::fmod},
    {L"min", [](double x, double y) { return std::min(x, y); }},
    {L"max", [](double x, double y) { return std::max(x, y); }}
};

bool space(wchar_t c) { return c == L' ' || c == L'\t' || c == L'\r'; }

constexpr auto undefined = std::numeric_limits<double>::quiet_NaN();

template<class Function>
double solve_implicit(const Function& residual, double seed) {
    if (!std::isfinite(seed)) return undefined;
    const auto solved = [&](double y, double f) {
        const auto scale = std::max(1., std::abs(y));
        if (!std::isfinite(f) || std::abs(f) > 2e-12 * scale) return false;
        // A small residual alone is insufficient when subtracting nearly equal large ordinates.
        const auto step = 1e-7 * scale;
        const auto before = residual(y - step), after = residual(y + step);
        const auto change = std::max(std::isfinite(before) ? std::abs(f - before) : 0.,
                                     std::isfinite(after) ? std::abs(f - after) : 0.);
        return change > 0. && std::abs(f) <= 2e-5 * change;
    };
    auto y = seed;
    auto f = residual(y);
    for (int iteration = 0; iteration < 36 && std::isfinite(f); ++iteration) {
        if (solved(y, f)) return y;
        const auto h = 1.5e-8 * std::max(1., std::abs(y));
        const auto left = residual(y - h), right = residual(y + h);
        const auto slope = std::isfinite(left) && std::isfinite(right) ? (right - left) / (2 * h) :
            std::isfinite(right) ? (right - f) / h : (f - left) / h;
        if (slope == 0 || !std::isfinite(slope)) break;
        auto delta = -f / slope;
        bool improved = false;
        for (int retry = 0; retry < 14; ++retry, delta /= 2) {
            const auto next = y + delta;
            if (!std::isfinite(next)) continue;
            const auto candidate = residual(next);
            if (solved(next, candidate)) return next;
            if (std::isfinite(candidate) && std::abs(candidate) < std::abs(f)) {
                y = next;
                f = candidate;
                improved = true;
                break;
            }
        }
        if (!improved) break;
    }
    const auto bisect = [&](double a, double b, double fa) {
        for (int i = 0; i < 80; ++i) {
            const auto middle = std::midpoint(a, b);
            if (middle == a || middle == b) break;
            const auto fm = residual(middle);
            if (solved(middle, fm)) return middle;
            if (!std::isfinite(fm)) break;
            if (std::signbit(fa) == std::signbit(fm)) {
                a = middle;
                fa = fm;
            } else {
                b = middle;
            }
        }
        return undefined;
    };
    std::array previous{seed, seed};
    const auto origin = residual(seed);
    std::array previous_f{origin, origin};
    auto radius = .125 * std::max(1e-3, std::abs(seed));
    for (int expansion = 0; expansion < 56; ++expansion, radius *= 2) {
        for (int side = 0; side < 2; ++side) {
            const auto point = seed + (side == 0 ? -radius : radius);
            if (!std::isfinite(point)) continue;
            const auto value = residual(point);
            if (solved(point, value)) return point;
            if (std::isfinite(value) && std::isfinite(previous_f[side]) &&
                std::signbit(value) != std::signbit(previous_f[side])) {
                const auto root = bisect(previous[side], point, previous_f[side]);
                if (std::isfinite(root)) return root;
            }
            previous[side] = point;
            previous_f[side] = value;
        }
    }
    return undefined;
}

struct DifferentialStep { double y, error; };

template<class Function>
DifferentialStep dormand_prince(const Function& f, double x, double y, double h, double end) {
    const auto k1 = f(x, y);
    const auto k2 = f(x + h / 5, y + h * (k1 / 5));
    const auto k3 = f(x + h * (3./10), y + h * (3./40*k1 + 9./40*k2));
    const auto k4 = f(x + h * (4./5), y + h * (44./45*k1 - 56./15*k2 + 32./9*k3));
    const auto k5 = f(x + h * (8./9), y + h * (19372./6561*k1 - 25360./2187*k2 + 64448./6561*k3 - 212./729*k4));
    const auto k6 = f(end, y + h * (9017./3168*k1 - 355./33*k2 + 46732./5247*k3 + 49./176*k4 - 5103./18656*k5));
    const auto next = y + h * (35./384*k1 + 500./1113*k3 + 125./192*k4 - 2187./6784*k5 + 11./84*k6);
    const auto k7 = f(end, next);
    const auto error = h * (71./57600*k1 - 71./16695*k3 + 71./1920*k4 - 17253./339200*k5 + 22./525*k6 - k7/40);
    return {next, error};
}

template<class Function>
bool integrate_to(const Function& f, double target, double& x, double& y, double& step,
                  double absolute_tolerance, std::size_t& remaining) {
    while (target != x) {
        if (remaining == 0) return false;
        --remaining;
        const auto distance = target - x;
        if (!std::isfinite(distance)) return false;
        if (step < 1e-15 * std::max(1., std::abs(distance))) return false;
        const auto magnitude = std::min(step, std::abs(distance));
        const auto h = std::copysign(magnitude, distance);
        const auto end = magnitude == std::abs(distance) ? target : x + h;
        if (end == x) return false;
        const auto trial = dormand_prince(f, x, y, end - x, end);
        const auto scale = absolute_tolerance + 2e-10 * std::max(std::abs(y), std::abs(trial.y));
        const auto error = std::isfinite(trial.y) ? std::abs(trial.error) / scale : undefined;
        if (error <= 1.) {
            x = end;
            y = trial.y;
        }
        step = magnitude * (std::isfinite(error) ? std::clamp(.9 * std::pow(error, -.2), .2, 5.) : .2);
    }
    return true;
}

}

std::wstring equation_identifier(std::wstring_view name) {
    std::wstring lower(name);
    for (auto& ch : lower) if (ch >= L'A' && ch <= L'Z') ch += L'a' - L'A';
    return lower;
}

struct Equation::Parser {
    enum class Kind { end, identifier, literal, symbol };
    struct Token { Kind kind = Kind::end; std::wstring_view text; };

    Equation& equation;
    std::wstring_view rest;
    Token token;
    std::map<std::wstring, std::size_t> parameters, locals;
    std::size_t line = 0;
    bool result = false;
    bool uses_y = false;

    [[noreturn]] void fail(std::wstring message) const {
        throw std::runtime_error(utf8(L"Equação, linha " + std::to_wstring(line) + L" · " + message));
    }

    void next() {
        while (!rest.empty() && space(rest.front())) rest.remove_prefix(1);
        if (rest.empty()) {
            token = {};
            return;
        }
        const auto ch = rest.front();
        std::size_t length = 1;
        if (letter(ch)) {
            while (length < rest.size() && (letter(rest[length]) || digit(rest[length]))) ++length;
            token = {Kind::identifier, rest.substr(0, length)};
        } else if (digit(ch) || ch == L'.') {
            length = 0;
            while (length < rest.size() && digit(rest[length])) ++length;
            if (length < rest.size() && rest[length] == L'.') ++length;
            while (length < rest.size() && digit(rest[length])) ++length;
            if (length < rest.size() && (rest[length] == L'e' || rest[length] == L'E')) {
                ++length;
                if (length < rest.size() && (rest[length] == L'+' || rest[length] == L'-')) ++length;
                const auto exponent_start = length;
                while (length < rest.size() && digit(rest[length])) ++length;
                if (length == exponent_start) fail(L"Expoente numérico incompleto.");
            }
            token = {Kind::literal, rest.substr(0, length)};
        } else {
            if (rest.size() > 1 && ((ch == L'<' && (rest[1] == L'=' || rest[1] == L'>')) ||
                                   (ch == L'>' && rest[1] == L'='))) ++length;
            token = {Kind::symbol, rest.substr(0, length)};
        }
        rest.remove_prefix(length);
    }

    bool take(std::wstring_view symbol) {
        if (token.text != symbol) return false;
        next();
        return true;
    }

    void expect(std::wstring_view symbol) {
        if (!take(symbol)) fail(L"Esperava `" + std::wstring(symbol) + L"`.");
    }

    std::size_t add(Node node) {
        if (node.depth > 96 || equation.nodes_.size() >= 4096) fail(L"A expressão é extensa demais.");
        equation.nodes_.push_back(node);
        return equation.nodes_.size() - 1;
    }

    std::size_t unary(Operation op, std::size_t child, Unary fn = nullptr) {
        return add({op, child, 0, 0, equation.nodes_[child].depth + 1, 0, fn});
    }

    std::size_t binary(Operation op, std::size_t a, std::size_t b, Binary fn = nullptr) {
        const auto depth = 1 + std::max(equation.nodes_[a].depth, equation.nodes_[b].depth);
        return add({op, a, b, 0, depth, 0, nullptr, fn});
    }

    std::size_t constant(double value) {
        Node node{Operation::constant};
        node.constant = value;
        return add(node);
    }

    static bool reserved(const std::wstring& name) {
        return name == L"x" || name == L"pi" || name == L"if" || name == L"not" || name == L"and" ||
               name == L"or" || unary_functions.contains(name) || binary_functions.contains(name);
    }

    std::size_t parameter(const std::wstring& name, const std::wstring& spelling) {
        const auto [it, inserted] = parameters.try_emplace(name, parameters.size());
        if (inserted) equation.parameters_.push_back(spelling);
        return it->second;
    }

    std::size_t primary(std::size_t depth) {
        if (take(L"(")) {
            const auto value = expression(1, depth + 1);
            expect(L")");
            return value;
        }
        if (token.kind == Kind::literal) {
            const auto value = number(token.text);
            if (!value) fail(L"Número inválido.");
            next();
            return constant(*value);
        }
        if (token.kind != Kind::identifier) fail(L"Esperava um número, parâmetro ou função.");
        const std::wstring spelling(token.text);
        const auto name = equation_identifier(spelling);
        next();
        if (take(L"(")) {
            if (name == L"pi") {
                expect(L")");
                return constant(std::numbers::pi);
            }
            const auto function = unary_functions.find(name);
            const auto pair = binary_functions.find(name);
            if (function == unary_functions.end() && pair == binary_functions.end() && name != L"if") {
                fail(L"Função desconhecida `" + spelling + L"`.");
            }
            const auto a = expression(1, depth + 1);
            if (function != unary_functions.end()) {
                expect(L")");
                return unary(Operation::unary_function, a, function->second);
            }
            expect(L",");
            const auto b = expression(1, depth + 1);
            if (pair != binary_functions.end()) {
                expect(L")");
                return binary(Operation::binary_function, a, b, pair->second);
            }
            expect(L",");
            const auto c = expression(1, depth + 1);
            expect(L")");
            return add({Operation::choose, a, b, c, 1 + std::max({equation.nodes_[a].depth,
                                                                equation.nodes_[b].depth, equation.nodes_[c].depth})});
        }
        if (name == L"x") return add({Operation::x});
        if (name == L"pi") return constant(std::numbers::pi);
        if (name == L"y") {
            if (equation.type_ == EquationType::explicit_value) fail(L"Y só pode aparecer à esquerda numa equação explícita.");
            if (equation.type_ == EquationType::differential && take(L"[")) {
                expect(L"0");
                expect(L"]");
                return add({Operation::parameter, parameter(L"y[0]", L"Y[0]")});
            }
            uses_y = true;
            return add({Operation::y});
        }
        if (reserved(name)) fail(L"Nome reservado `" + spelling + L"`.");
        if (const auto it = locals.find(name); it != locals.end()) return add({Operation::local, it->second});
        return add({Operation::parameter, parameter(name, spelling)});
    }

    std::size_t expression(int minimum, std::size_t depth) {
        if (depth > 96) fail(L"Há níveis demais na expressão.");
        std::size_t left;
        if (take(L"+")) left = expression(6, depth + 1);
        else if (take(L"-")) left = unary(Operation::negative, expression(6, depth + 1));
        else if (token.kind == Kind::identifier && equation_identifier(token.text) == L"not") {
            next();
            left = unary(Operation::logical_not, expression(3, depth + 1));
        } else {
            left = primary(depth);
        }
        struct Infix { Operation op; int precedence; };
        static const std::map<std::wstring_view, Infix> operators{
            {L"or", {Operation::logical_or, 1}}, {L"and", {Operation::logical_and, 2}},
            {L"=", {Operation::equal, 3}}, {L"<>", {Operation::not_equal, 3}},
            {L"<", {Operation::less, 3}}, {L">", {Operation::greater, 3}},
            {L"<=", {Operation::less_equal, 3}}, {L">=", {Operation::greater_equal, 3}},
            {L"+", {Operation::add, 4}}, {L"-", {Operation::subtract, 4}},
            {L"*", {Operation::multiply, 5}}, {L"/", {Operation::divide, 5}},
            {L"^", {Operation::power, 6}}
        };
        for (;;) {
            const auto it = operators.find(equation_identifier(token.text));
            if (it == operators.end() || it->second.precedence < minimum) return left;
            const auto [op, precedence] = it->second;
            next();
            const auto right = expression(precedence + (op == Operation::power ? 0 : 1), depth + 1);
            left = binary(op, left, right);
        }
    }

    void statement(std::wstring_view text, std::size_t source_line) {
        line = source_line;
        if (result) fail(L"Instrução após a definição final da resposta.");
        rest = text;
        next();
        if (token.kind != Kind::identifier) fail(L"Esperava um nome antes do sinal de igualdade.");
        const auto name = equation_identifier(token.text);
        if (reserved(name) || locals.contains(name)) fail(L"Variável reservada ou já definida.");
        next();
        if (name == L"y" && equation.type_ == EquationType::differential) expect(L"'");
        expect(L"=");
        const auto value = expression(1, 0);
        if (token.kind != Kind::end) fail(L"Texto inesperado depois da expressão.");
        if (parameters.contains(name)) fail(L"Defina a variável antes de usá-la.");
        locals.emplace(name, equation.statements_.size());
        equation.statements_.push_back(value);
        result = name == L"y";
    }
};

Equation::Equation(std::wstring_view definition, EquationType type, double x0) : type_(type), x0_(x0) {
    if (static_cast<unsigned>(type) > static_cast<unsigned>(EquationType::differential) || !std::isfinite(x0)) {
        throw std::runtime_error("Tipo de equação ou X0 inválido.");
    }
    if (definition.size() > 16384) throw std::runtime_error("A definição da equação é extensa demais.");
    Parser parser{*this};
    std::wstring pending;
    std::size_t line = 0, start = 0;
    bool continued = false;
    while (!definition.empty()) {
        const auto end = definition.find(L'\n');
        auto part = definition.substr(0, end);
        if (end == std::wstring_view::npos) definition = {};
        else definition.remove_prefix(end + 1);
        ++line;
        if (!continued) start = line;
        part = part.substr(0, part.find(L';'));
        while (!part.empty() && space(part.back())) part.remove_suffix(1);
        if (part.empty()) continue;
        continued = part.back() == L'\\';
        pending += continued ? part.substr(0, part.size() - 1) : part;
        if (continued) {
            pending += L' ';
        } else {
            parser.statement(pending, start);
            pending.clear();
        }
    }
    if (continued || !parser.result) {
        throw std::runtime_error(type_ == EquationType::differential ? "A última instrução deve definir Y' por completo." :
                                                                      "A última instrução deve definir Y por completo.");
    }
    if (type_ == EquationType::implicit_value && !parser.uses_y) {
        throw std::runtime_error("Uma equação implícita deve usar Y também à direita do sinal de igualdade.");
    }
    if (type_ == EquationType::differential) initial_y_ = parser.parameter(L"y[0]", L"Y[0]");
}

double Equation::evaluate(std::size_t index, double x, double y, std::span<const double> parameters,
                          std::span<const double> locals) const {
    const auto& node = nodes_[index];
    const auto get = [&](std::size_t child) { return evaluate(child, x, y, parameters, locals); };
    const auto a = [&] { return get(node.left); };
    const auto b = [&] { return get(node.right); };
    switch (node.op) {
    case Operation::constant: return node.constant;
    case Operation::x: return x;
    case Operation::y: return y;
    case Operation::parameter: return parameters[node.left];
    case Operation::local: return locals[node.left];
    case Operation::negative: return -a();
    case Operation::logical_not: return !a();
    case Operation::add: return a() + b();
    case Operation::subtract: return a() - b();
    case Operation::multiply: return a() * b();
    case Operation::divide: return a() / b();
    case Operation::power: return std::pow(a(), b());
    case Operation::less: return a() < b();
    case Operation::greater: return a() > b();
    case Operation::less_equal: return a() <= b();
    case Operation::greater_equal: return a() >= b();
    case Operation::equal: return a() == b();
    case Operation::not_equal: return a() != b();
    case Operation::logical_and: return a() && b();
    case Operation::logical_or: return a() || b();
    case Operation::unary_function: return node.unary(a());
    case Operation::binary_function: return node.binary(a(), b());
    case Operation::choose: return a() ? b() : get(node.other);
    }
    return undefined;
}

double Equation::right_side(double x, double y, std::span<const double> parameters, std::vector<double>& locals) const {
    if (statements_.size() == 1) return evaluate(statements_.front(), x, y, parameters, {});
    locals.clear();
    for (auto statement : statements_) locals.push_back(evaluate(statement, x, y, parameters, locals));
    return locals.back();
}

double Equation::value(double x, std::span<const double> parameters) const {
    if (type_ != EquationType::explicit_value) return values(std::span(&x, 1), parameters).front();
    if (parameters.size() != parameters_.size()) throw std::runtime_error("Número de parâmetros incompatível com a equação.");
    std::vector<double> locals;
    return right_side(x, 0., parameters, locals);
}

std::vector<double> Equation::values(std::span<const double> coordinates, std::span<const double> parameters,
                                     std::span<const double> guesses) const {
    if (parameters.size() != parameters_.size() || (!guesses.empty() && guesses.size() != coordinates.size())) {
        throw std::runtime_error("Número de parâmetros ou estimativas incompatível com a equação.");
    }
    std::vector<double> results(coordinates.size(), undefined);
    std::vector<double> locals;
    const auto rhs = [&](double x, double y) { return right_side(x, y, parameters, locals); };
    if (type_ == EquationType::explicit_value) {
        std::transform(coordinates.begin(), coordinates.end(), results.begin(), [&](double x) { return rhs(x, 0.); });
    } else if (type_ == EquationType::implicit_value) {
        double continuation = undefined;
        for (std::size_t i = 0; i < coordinates.size(); ++i) {
            if (i && coordinates[i] == coordinates[i - 1] && std::isfinite(results[i - 1])) {
                results[i] = results[i - 1];
                continue;
            }
            const auto seed = !guesses.empty() && std::isfinite(guesses[i]) ? guesses[i] : 0.;
            const auto residual = [&](double y) { return rhs(coordinates[i], y) - y; };
            const auto start = std::isfinite(continuation) ? continuation : seed;
            auto root = solve_implicit(residual, start);
            if (!std::isfinite(root) && start != seed) root = solve_implicit(residual, seed);
            results[i] = root;
            if (std::isfinite(root)) continuation = root;
        }
    } else {
        const auto first_forward = static_cast<std::size_t>(
            std::lower_bound(coordinates.begin(), coordinates.end(), x0_) - coordinates.begin());
        const auto initial = parameters[initial_y_];
        const auto absolute_tolerance = 1e-12 * std::max(1e-3, std::abs(initial));
        const auto integrate = [&](auto sequence) {
            auto x = x0_, y = initial, step = std::numeric_limits<double>::infinity();
            auto budget = std::max<std::size_t>(10'000, coordinates.size() * 80);
            for (auto i : sequence) {
                if (!integrate_to(rhs, coordinates[i], x, y, step, absolute_tolerance, budget)) break;
                results[i] = y;
            }
        };
        integrate(std::views::iota(first_forward, coordinates.size()));
        integrate(std::views::iota(std::size_t{0}, first_forward) | std::views::reverse);
    }
    return results;
}

void validate_equation_settings(const Equation& equation, std::span<const EquationParameter> settings) {
    const auto& names = equation.parameters();
    if (names.size() != settings.size() || names.empty()) {
        throw std::runtime_error("Configure os valores iniciais dos parâmetros identificados na equação.");
    }
    for (std::size_t i = 0; i < names.size(); ++i) {
        const auto& parameter = settings[i];
        if (equation_identifier(names[i]) != equation_identifier(parameter.name) || !std::isfinite(parameter.initial) ||
            static_cast<unsigned>(parameter.basis) > static_cast<unsigned>(StartBasis::ymean) ||
            static_cast<unsigned>(parameter.mode) > static_cast<unsigned>(ParameterMode::fixed)) {
            throw std::runtime_error("A configuração dos parâmetros não corresponde à equação.");
        }
        if ((parameter.lower && !std::isfinite(*parameter.lower)) ||
            (parameter.upper && !std::isfinite(*parameter.upper)) ||
            (parameter.lower && parameter.upper && *parameter.lower >= *parameter.upper)) {
            throw std::runtime_error("Forneça limites finitos e um mínimo menor que o máximo.");
        }
        if (parameter.mode == ParameterMode::fixed &&
            (parameter.basis != StartBasis::constant || parameter.lower || parameter.upper)) {
            throw std::runtime_error("Use um valor numérico constante para um parâmetro fixo.");
        }
    }
}

}
