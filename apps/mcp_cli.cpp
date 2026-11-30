// mcp_cli: price an option by Monte Carlo and print it next to its reference.
//
//   mcp_cli --type call --spot 100 --strike 105 --vol 0.2 --paths 4000000 --cv --greeks
//   mcp_cli --type asian --steps 52 --cv
//   mcp_cli --type upout --barrier 120 --steps 252
//   mcp_cli --type put --strike 90 --implied-vol 1.25
#include <cmath>
#include <concepts>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>

#include "mcp/analytic/black_scholes.hpp"
#include "mcp/analytic/exotics.hpp"
#include "mcp/analytic/implied_vol.hpp"
#include "mcp/engine/estimate.hpp"
#include "mcp/engine/mc_engine.hpp"
#include "mcp/greeks/gbm_greeks.hpp"
#include "mcp/models/gbm.hpp"
#include "mcp/payoffs/european.hpp"
#include "mcp/payoffs/path_dependent.hpp"
#include "mcp/payoffs/virtual_payoff.hpp"

namespace {

struct Args {
    std::string type = "call";        // call | put | digital | asian | upout
    std::string dispatch = "static";  // static | virtual | virtual-block
    double spot = 100.0;
    double strike = 100.0;
    double rate = 0.05;
    double div = 0.0;
    double vol = 0.2;
    double maturity = 1.0;
    double barrier = 0.0;
    double bump = 0.01;  // relative
    double implied_price = std::numeric_limits<double>::quiet_NaN();
    bool antithetic = false;
    bool cv = false;
    bool greeks = false;
    std::uint64_t pilot = 0;
    mcp::McConfig mc;
};

void print_usage() {
    std::puts(
        "usage: mcp_cli [options]\n"
        "  --type call|put|digital|asian|upout             (default call)\n"
        "       digital: pays 1 if S(T) > K;  asian: arithmetic-average call;\n"
        "       upout: up-and-out call. asian/upout monitor at the --steps dates.\n"
        "  --spot S                 spot price             (default 100)\n"
        "  --strike K               strike                 (default 100)\n"
        "  --rate r                 risk-free rate         (default 0.05)\n"
        "  --div q                  dividend yield         (default 0)\n"
        "  --vol sigma              volatility             (default 0.2)\n"
        "  --maturity T             years to expiry        (default 1)\n"
        "  --barrier B              up-and-out barrier     (required for upout)\n"
        "  --paths N                number of paths        (default 1000000)\n"
        "  --steps M                time steps             (default 1)\n"
        "  --seed n                 RNG seed               (default 42)\n"
        "  --threads n              worker threads, 0=all  (default 0)\n"
        "  --block n                paths per block        (default 1024)\n"
        "  --dispatch static|virtual|virtual-block         (default static; call/put only)\n"
        "  --antithetic             antithetic variates (N pairs)\n"
        "  --cv                     control variate: S(T) for call/put/digital,\n"
        "                           geometric Asian for asian\n"
        "  --pilot N                with --cv: estimate beta on N extra independent paths\n"
        "  --greeks                 call/put/digital: delta, vega, gamma by pathwise,\n"
        "                           likelihood ratio and bump-and-revalue\n"
        "  --bump h                 relative bump for --greeks (default 0.01)\n"
        "  --implied-vol PRICE      implied vol of a call/put PRICE, then exit");
}

Args parse(int argc, char** argv) {
    Args a;
    for (int i = 1; i < argc; ++i) {
        const std::string flag = argv[i];
        if (flag == "--help" || flag == "-h") {
            print_usage();
            std::exit(0);
        }
        if (flag == "--antithetic") { a.antithetic = true; continue; }
        if (flag == "--cv") { a.cv = true; continue; }
        if (flag == "--greeks") { a.greeks = true; continue; }
        if (i + 1 >= argc) throw std::invalid_argument("missing value for " + flag);
        const std::string value = argv[++i];
        if (flag == "--type") a.type = value;
        else if (flag == "--dispatch") a.dispatch = value;
        else if (flag == "--spot") a.spot = std::stod(value);
        else if (flag == "--strike") a.strike = std::stod(value);
        else if (flag == "--rate") a.rate = std::stod(value);
        else if (flag == "--div") a.div = std::stod(value);
        else if (flag == "--vol") a.vol = std::stod(value);
        else if (flag == "--maturity") a.maturity = std::stod(value);
        else if (flag == "--barrier") a.barrier = std::stod(value);
        else if (flag == "--bump") a.bump = std::stod(value);
        else if (flag == "--implied-vol") a.implied_price = std::stod(value);
        else if (flag == "--pilot") a.pilot = std::stoull(value);
        else if (flag == "--paths") a.mc.n_paths = std::stoull(value);
        else if (flag == "--steps") a.mc.n_steps = static_cast<std::size_t>(std::stoull(value));
        else if (flag == "--seed") a.mc.seed = std::stoull(value);
        else if (flag == "--threads") a.mc.n_threads = static_cast<unsigned>(std::stoul(value));
        else if (flag == "--block") a.mc.block_size = static_cast<std::size_t>(std::stoull(value));
        else throw std::invalid_argument("unknown option " + flag);
    }
    const bool vanilla = a.type == "call" || a.type == "put";
    if (!vanilla && a.type != "digital" && a.type != "asian" && a.type != "upout")
        throw std::invalid_argument("--type must be call, put, digital, asian or upout");
    if (!(a.spot > 0.0) || !(a.strike > 0.0)) throw std::invalid_argument("spot and strike must be positive");
    if (!(a.vol > 0.0)) throw std::invalid_argument("vol must be positive");
    if (!(a.bump > 0.0)) throw std::invalid_argument("--bump must be positive");
    if (a.antithetic && a.cv) throw std::invalid_argument("choose one of --antithetic and --cv");
    if (a.dispatch != "static" && (!vanilla || a.antithetic || a.cv))
        throw std::invalid_argument("--dispatch virtual* is for plain call/put pricing only");
    if (a.type == "upout" && !(a.barrier > a.spot))
        throw std::invalid_argument("upout needs --barrier above the spot");
    if (a.greeks && (a.type == "asian" || a.type == "upout"))
        throw std::invalid_argument("--greeks is for call, put and digital");
    if (!std::isnan(a.implied_price) && !vanilla)
        throw std::invalid_argument("--implied-vol needs --type call or put");
    return a;
}

// Dispatch comparison: the same call/put through a virtual interface.
mcp::McResult price_virtual(const mcp::Gbm& model, const Args& a) {
    const bool call = a.type == "call";
    if (a.dispatch == "virtual") {
        const mcp::VirtualCall c(a.strike);
        const mcp::VirtualPut p(a.strike);
        const mcp::IPayoff& payoff = call ? static_cast<const mcp::IPayoff&>(c) : p;
        return mcp::price(model, mcp::VirtualPayoff(payoff), a.maturity, a.mc);
    }
    if (a.dispatch == "virtual-block") {
        const mcp::VirtualBlockCall c(a.strike);
        const mcp::VirtualBlockPut p(a.strike);
        const mcp::IPayoff& payoff = call ? static_cast<const mcp::IPayoff&>(c) : p;
        return mcp::price(model, mcp::VirtualPayoff(payoff), a.maturity, a.mc);
    }
    throw std::invalid_argument("--dispatch must be static, virtual or virtual-block");
}

// Plain, antithetic or control-variate price, per the flags.
template <class P, class Ctl>
mcp::McResult price_static(const mcp::Gbm& model, const P& payoff, const Ctl& control,
                           const Args& a) {
    if (a.cv) {
        if constexpr (std::same_as<Ctl, mcp::NoControl>) {
            throw std::invalid_argument("--cv is not available for this --type");
        } else {
            const mcp::Estimate e = mcp::price_cv(model, payoff, control, a.maturity, a.mc);
            const double ratio = e.plain.std_error / e.controlled.std_error;
            std::printf("control variate     beta %.6f (%s)  corr %.6f  VRF %.1f\n", e.beta,
                        control.pilot_paths > 0 ? "pilot sample" : "same sample", e.corr,
                        ratio * ratio);
            std::printf("  without control   %.6f +/- %.6f (same paths)\n", e.plain.price,
                        e.plain.std_error);
            return e.controlled;
        }
    }
    return a.antithetic ? mcp::price_antithetic(model, payoff, a.maturity, a.mc)
                        : mcp::price(model, payoff, a.maturity, a.mc);
}

void print_mc(const mcp::McResult& mc) {
    std::printf("Monte Carlo price   %.6f\n", mc.price);
    std::printf("  standard error    %.6f\n", mc.std_error);
    std::printf("  95%% CI            [%.6f, %.6f]\n", mc.ci_lo, mc.ci_hi);
    std::printf("wall time           %.3f s  (%.1f M paths/s, %u threads)\n", mc.wall_seconds,
                static_cast<double>(mc.n_paths) / mc.wall_seconds / 1e6, mc.n_threads);
}

void print_ref(const char* name, double ref, const mcp::McResult& mc) {
    const double diff = mc.price - ref;
    std::printf("%-19s %.6f   MC - ref %+.6f (%+.2f standard errors)\n", name, ref, diff,
                mc.std_error > 0.0 ? diff / mc.std_error : 0.0);
}

void greek_row(const char* name, const mcp::McResult& r, double ref) {
    std::printf("  %-26s %12.6f %10.6f %12.6f %+8.2f\n", name, r.price, r.std_error, ref,
                r.std_error > 0.0 ? (r.price - ref) / r.std_error : 0.0);
}

template <class F>
void print_greeks(const mcp::Gbm& m, const F& f, const Args& a, double delta, double vega,
                  double gamma) {
    using mcp::Greek;
    using mcp::GreekMethod;
    const auto fn = [&](Greek g, GreekMethod meth) {
        return mcp::price(m, mcp::GbmGreek<F>{m, a.maturity, f, g, meth}, a.maturity, a.mc);
    };
    const double hs = a.bump * a.spot, hv = a.bump * a.vol;
    std::printf("\n  %-26s %12s %10s %12s %8s\n", "Greek / estimator", "estimate", "std err",
                "closed form", "z");
    greek_row("delta  pathwise", fn(Greek::Delta, GreekMethod::Pathwise), delta);
    greek_row("delta  likelihood ratio", fn(Greek::Delta, GreekMethod::LikelihoodRatio), delta);
    greek_row("delta  bump (CRN)", mcp::bump_delta(m, f, a.maturity, a.mc, hs), delta);
    greek_row("vega   pathwise", fn(Greek::Vega, GreekMethod::Pathwise), vega);
    greek_row("vega   likelihood ratio", fn(Greek::Vega, GreekMethod::LikelihoodRatio), vega);
    greek_row("vega   bump (CRN)", mcp::bump_vega(m, f, a.maturity, a.mc, hv), vega);
    greek_row("gamma  likelihood ratio", fn(Greek::Gamma, GreekMethod::LikelihoodRatio), gamma);
    greek_row("gamma  bump (CRN)", mcp::bump_gamma(m, f, a.maturity, a.mc, hs), gamma);
    std::printf("  bumps: central, spot +/- %g, vol +/- %g (bias O(h^2))\n", hs, hv);
}

int implied_vol_mode(const Args& a) {
    using namespace mcp::analytic;
    const OptionType type = a.type == "call" ? OptionType::Call : OptionType::Put;
    const IvResult iv =
        implied_vol(type, a.implied_price, {a.spot, a.strike, a.rate, a.div, 0.0, a.maturity});
    switch (iv.status) {
        case IvStatus::Ok:
            std::printf("implied vol %.10f  (%d Black-Scholes evaluations, %s)\n", iv.vol,
                        iv.evaluations, iv.used_brent ? "Newton then Brent" : "Newton");
            return 0;
        case IvStatus::BelowLowerBound:
            std::puts("no implied vol: price is at or below the no-arbitrage lower bound");
            return 2;
        case IvStatus::AboveUpperBound:
            std::puts("no implied vol: price is at or above the no-arbitrage upper bound");
            return 2;
        default:
            std::puts("implied vol solver did not converge");
            return 2;
    }
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const Args a = parse(argc, argv);
        if (!std::isnan(a.implied_price)) return implied_vol_mode(a);

        using mcp::analytic::OptionType;
        const mcp::Gbm model{a.spot, a.rate, a.div, a.vol};
        const mcp::analytic::BsInputs in{a.spot, a.strike, a.rate, a.div, a.vol, a.maturity};
        const double df = model.discount_factor(a.maturity);
        // Control for terminal payoffs: S(T), E[S(T)] = S0 e^{(r-q)T}. Discounting
        // it only rescales beta, so this is the "discounted underlying" control.
        const mcp::Control<mcp::Forward> spot_control{
            mcp::Forward{0.0}, a.spot * std::exp((a.rate - a.div) * a.maturity), a.pilot};

        std::printf("%s  S=%g K=%g r=%g q=%g sigma=%g T=%g", a.type.c_str(), a.spot, a.strike,
                    a.rate, a.div, a.vol, a.maturity);
        if (a.type == "upout") std::printf(" B=%g", a.barrier);
        std::printf("\npaths=%llu steps=%llu seed=%llu block=%llu dispatch=%s%s\n\n",
                    static_cast<unsigned long long>(a.mc.n_paths),
                    static_cast<unsigned long long>(a.mc.n_steps),
                    static_cast<unsigned long long>(a.mc.seed),
                    static_cast<unsigned long long>(a.mc.block_size), a.dispatch.c_str(),
                    a.antithetic ? " antithetic" : "");

        if (a.type == "call" || a.type == "put") {
            const bool call = a.type == "call";
            const auto bs = mcp::analytic::black_scholes(call ? OptionType::Call : OptionType::Put, in);
            const mcp::McResult mc =
                a.dispatch != "static" ? price_virtual(model, a)
                : call ? price_static(model, mcp::EuropeanCall{a.strike}, spot_control, a)
                       : price_static(model, mcp::EuropeanPut{a.strike}, spot_control, a);
            print_mc(mc);
            print_ref("Black-Scholes price", bs.price, mc);
            std::printf("  delta %.6f  gamma %.6f  vega %.6f  theta %.6f  rho %.6f\n", bs.delta,
                        bs.gamma, bs.vega, bs.theta, bs.rho);
            if (a.greeks) {
                if (call) print_greeks(model, mcp::EuropeanCall{a.strike}, a, bs.delta, bs.vega, bs.gamma);
                else print_greeks(model, mcp::EuropeanPut{a.strike}, a, bs.delta, bs.vega, bs.gamma);
            }
        } else if (a.type == "digital") {
            const mcp::DigitalCall payoff{a.strike};
            const auto ref = mcp::analytic::digital_call(in);
            const mcp::McResult mc = price_static(model, payoff, spot_control, a);
            print_mc(mc);
            print_ref("closed form", ref.price, mc);
            if (a.greeks) {
                print_greeks(model, payoff, a, ref.delta, ref.vega, ref.gamma);
                const double eps = a.bump * a.spot;
                const mcp::SmoothedDigitalCall ramp{a.strike, 1.0, eps};
                greek_row("delta  pathwise, smoothed",
                          mcp::price(model,
                                     mcp::GbmGreek<mcp::SmoothedDigitalCall>{
                                         model, a.maturity, ramp, mcp::Greek::Delta,
                                         mcp::GreekMethod::Pathwise},
                                     a.maturity, a.mc),
                          ref.delta);
                std::printf("  pathwise is exactly 0 for the digital (wrong); the smoothed row\n"
                            "  replaces the jump by a ramp of half-width %g (bias O(eps^2)).\n", eps);
            }
        } else if (a.type == "asian") {
            const double geo = mcp::analytic::geometric_asian_call(in, a.mc.n_steps);
            const mcp::Control<mcp::GeometricAsianCall> control{
                mcp::GeometricAsianCall{a.strike}, geo / df, a.pilot};
            print_mc(price_static(model, mcp::ArithmeticAsianCall{a.strike}, control, a));
            std::printf("geometric Asian     %.6f  (closed form; a lower bound, and the control)\n", geo);
        } else {  // upout
            const mcp::McResult mc =
                price_static(model, mcp::UpAndOutCall{a.strike, a.barrier}, mcp::NoControl{}, a);
            print_mc(mc);
            const double dt = a.maturity / static_cast<double>(a.mc.n_steps);
            print_ref("continuous barrier", mcp::analytic::up_and_out_call(in, a.barrier), mc);
            print_ref("  with BGK shift",
                      mcp::analytic::up_and_out_call(
                          in, mcp::analytic::bgk_barrier(a.barrier, a.vol, dt, +1.0)),
                      mc);
        }
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "error: %s\n", e.what());
        print_usage();
        return 1;
    }
}
