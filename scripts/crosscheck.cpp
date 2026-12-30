// Independent zero-dependency ISO C++17 cross-check for PC-849
// (Feinberg-Zee random hopping model: Theorems 1, 2, 3, 4 and periodic orbit counts).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror crosscheck.cpp -o crosscheck

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using cd = std::complex<double>;
using Mat2 = std::array<std::array<cd, 2>, 2>;

static Mat2 mat_mul(const Mat2& A, const Mat2& B) {
    Mat2 C{};
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j];
    return C;
}

static Mat2 mat_eye() {
    return Mat2{{{cd(1, 0), cd(0, 0)}, {cd(0, 0), cd(1, 0)}}};
}

static Mat2 mat_pow(Mat2 A, int p) {
    Mat2 R = mat_eye();
    while (p > 0) {
        if (p & 1) R = mat_mul(R, A);
        A = mat_mul(A, A);
        p >>= 1;
    }
    return R;
}

static cd mat_trace(const Mat2& A) { return A[0][0] + A[1][1]; }
static cd mat_det(const Mat2& A) { return A[0][0] * A[1][1] - A[0][1] * A[1][0]; }

static Mat2 transfer_bond(cd z, int b) {
    return Mat2{{{z, cd(-b, 0)}, {cd(1, 0), cd(0, 0)}}};
}

static Mat2 transfer_word(cd z, const std::vector<int>& w) {
    Mat2 M = mat_eye();
    for (int b : w) M = mat_mul(transfer_bond(z, b), M);
    return M;
}

// Conservative outward-rounded 1D real interval using std::nextafter.
struct Iv {
    double lo;
    double hi;
    static Iv point(double x) { return {x, x}; }
    static double dn(double x) { return std::nextafter(x, -std::numeric_limits<double>::infinity()); }
    static double up(double x) { return std::nextafter(x, std::numeric_limits<double>::infinity()); }
};

static Iv iv_add(Iv a, Iv b) { return {Iv::dn(a.lo + b.lo), Iv::up(a.hi + b.hi)}; }
static Iv iv_mul(Iv a, Iv b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    return {Iv::dn(std::min({p1, p2, p3, p4})), Iv::up(std::max({p1, p2, p3, p4}))};
}
static Iv iv_pow(Iv a, int n) {
    Iv r = Iv::point(1.0);
    for (int i = 0; i < n; ++i) r = iv_mul(r, a);
    return r;
}

// Exact integer polynomial q_u(lam) (highest degree first)
static std::vector<int64_t> q_poly_int(const std::vector<int>& u) {
    std::vector<int64_t> p2 = {1};
    std::vector<int64_t> p1 = {1, 0};
    for (int b : u) {
        std::vector<int64_t> a = p1;
        a.push_back(0);
        size_t pad = a.size() - p2.size();
        std::vector<int64_t> c(a.size(), 0);
        for (size_t i = 0; i < a.size(); ++i) {
            c[i] = a[i] - (i >= pad ? static_cast<int64_t>(b) * p2[i - pad] : 0);
        }
        p2 = std::move(p1);
        p1 = std::move(c);
    }
    return p1;
}

static std::vector<int64_t> p_poly_S(const std::vector<int>& u) {
    auto q = q_poly_int(u);
    q.push_back(0);
    return q;
}

static cd eval_poly(const std::vector<int64_t>& coeffs, cd z) {
    cd acc(0, 0);
    for (int64_t c : coeffs) acc = acc * z + cd(static_cast<double>(c), 0);
    return acc;
}

static std::pair<Iv, Iv> eval_poly_and_deriv_iv(const std::vector<int64_t>& coeffs, Iv x) {
    Iv val = Iv::point(0.0);
    Iv der = Iv::point(0.0);
    size_t deg = coeffs.size() - 1;
    for (size_t i = 0; i < coeffs.size(); ++i) {
        int pw = static_cast<int>(deg - i);
        Iv c = Iv::point(static_cast<double>(coeffs[i]));
        val = iv_add(val, iv_mul(c, iv_pow(x, pw)));
        if (pw >= 1) {
            Iv dc = Iv::point(static_cast<double>(coeffs[i] * pw));
            der = iv_add(der, iv_mul(dc, iv_pow(x, pw - 1)));
        }
    }
    return {val, der};
}

// Compute residual of Schur-complement identity on a periodic lifted word (for Theorem 1).
static double check_schur_periodic(const std::vector<int>& u, const std::vector<int>& b_per, cd lam) {
    int n = static_cast<int>(u.size()) + 2;
    int sig_u = 1;
    for (int x : u) sig_u *= x;
    int eps = 1;
    std::vector<int> eps_seq;
    for (int bm : b_per) {
        eps = -sig_u * bm * eps;
        eps_seq.push_back(eps);
    }
    std::vector<int> b2 = b_per;
    if (eps != 1) {
        b2.insert(b2.end(), b_per.begin(), b_per.end());
        eps_seq.clear();
        eps = 1;
        for (int bm : b2) {
            eps = -sig_u * bm * eps;
            eps_seq.push_back(eps);
        }
        if (eps != 1) throw std::runtime_error("epsilon failed to close");
    }
    int M = static_cast<int>(b2.size());
    int N = M * n;
    std::vector<int> c(N, 0);
    for (int m = 0; m < M; ++m) {
        c[m * n] = -eps_seq[m];
        c[m * n + 1] = eps_seq[m];
        for (size_t r = 0; r < u.size(); ++r) c[m * n + 2 + static_cast<int>(r)] = u[r];
    }
    auto q_coeffs = q_poly_int(u);
    auto p_coeffs = p_poly_S(u);
    cd qv = eval_poly(q_coeffs, lam);
    cd pv = eval_poly(p_coeffs, lam);

    // Solve internal blocks for arbitrary deterministic hub vector psi_hub
    std::vector<cd> psi_hub(M);
    for (int m = 0; m < M; ++m) {
        psi_hub[m] = cd(std::cos(0.7 * m + 0.3), std::sin(1.1 * m - 0.5));
    }
    std::vector<cd> psi(N, cd(0, 0));
    for (int m = 0; m < M; ++m) psi[m * n] = psi_hub[m];

    // Gaussian elimination on each (n-1)x(n-1) block M_u(lam)
    int sz = n - 1;
    for (int m = 0; m < M; ++m) {
        std::vector<std::vector<cd>> A(sz, std::vector<cd>(sz + 1, cd(0, 0)));
        for (int i = 0; i < sz; ++i) A[i][i] = lam;
        for (int i = 0; i < sz - 1; ++i) {
            A[i][i + 1] = cd(-1, 0);
            A[i + 1][i] = cd(-u[i], 0);
        }
        A[0][sz] = cd(eps_seq[m], 0) * psi_hub[m];
        A[sz - 1][sz] += psi_hub[(m + 1) % M];
        for (int i = 0; i < sz; ++i) {
            int piv = i;
            for (int r = i + 1; r < sz; ++r)
                if (std::abs(A[r][i]) > std::abs(A[piv][i])) piv = r;
            std::swap(A[i], A[piv]);
            cd div = A[i][i];
            for (int j = i; j <= sz; ++j) A[i][j] /= div;
            for (int r = 0; r < sz; ++r) {
                if (r == i) continue;
                cd fac = A[r][i];
                for (int j = i; j <= sz; ++j) A[r][j] -= fac * A[i][j];
            }
        }
        for (int i = 0; i < sz; ++i) psi[m * n + 1 + i] = A[i][sz];
    }

    double max_err = 0.0;
    for (int j = 0; j < N; ++j) {
        cd res = psi[(j + 1) % N] + cd(c[j], 0) * psi[(j + N - 1) % N] - lam * psi[j];
        if (j % n != 0) {
            max_err = std::max(max_err, std::abs(res));
        } else {
            int m = j / n;
            cd hub_lhs = qv * res;
            cd hub_rhs = psi_hub[(m + 1) % M] + cd(b2[m], 0) * psi_hub[(m + M - 1) % M] - pv * psi_hub[m];
            max_err = std::max(max_err, std::abs(hub_lhs - hub_rhs));
        }
    }
    return max_err;
}

static std::pair<cd, cd> eigvals2(const Mat2& M) {
    cd tr = mat_trace(M);
    cd dt = mat_det(M);
    cd disc = std::sqrt(tr * tr - cd(4, 0) * dt);
    cd l1 = cd(0.5, 0) * (tr + disc);
    cd l2 = cd(0.5, 0) * (tr - disc);
    if (std::abs(l1) >= std::abs(l2)) return {l1, l2};
    return {l2, l1};
}

static std::array<cd, 2> eigvec2(const Mat2& M, cd lam) {
    cd a = M[0][0] - lam, b = M[0][1];
    cd c = M[1][0], d = M[1][1] - lam;
    std::array<cd, 2> v1 = {-b, a};
    std::array<cd, 2> v2 = {d, -c};
    double n1 = std::hypot(std::abs(v1[0]), std::abs(v1[1]));
    double n2 = std::hypot(std::abs(v2[0]), std::abs(v2[1]));
    auto v = (n1 >= n2) ? v1 : v2;
    double nv = std::max(n1, n2);
    return {v[0] / nv, v[1] / nv};
}

static cd det2(const std::array<cd, 2>& u, const std::array<cd, 2>& v) {
    return u[0] * v[1] - u[1] * v[0];
}

// Check Mobius disk image: f(w) = (a*w + b)/(c*w + d), disk |w - z0| <= r (pole outside).
static bool mobius_disk_image(const Mat2& M, cd z0, double r, cd& out_c, double& out_r) {
    cd a = M[0][0], b = M[0][1], c = M[1][0], d = M[1][1];
    double cr = std::abs(c) * r;
    double den_c = std::abs(c * z0 + d);
    if (den_c <= cr * 1.000001) return false; // pole inside or on boundary
    cd alpha = (c * z0 + d);
    cd num = (a * z0 + b) * std::conj(alpha) - a * std::conj(c) * r * r;
    double den = std::norm(alpha) - std::norm(c) * r * r;
    out_c = num / den;
    out_r = std::abs(a * d - b * c) * r / den;
    return true;
}

// Rigorous lower bound on min_{|w - z0| <= r} ||M [w,1]^T|| / ||[w,1]^T|| via fine grid + Lipschitz!
static double certified_min_expansion(const Mat2& M, cd z0, double r, int grid_n) {
    // Lipschitz constant of f(w) = ||M v|| / ||v|| where v = [w,1]/sqrt(|w|^2+1):
    // ||dv/dw|| <= 1, so |df/dw| <= ||M||_2 (spectral norm bound <= Frobenius norm).
    double frob = std::sqrt(std::norm(M[0][0]) + std::norm(M[0][1]) +
                            std::norm(M[1][0]) + std::norm(M[1][1]));
    double h = (2.0 * r) / grid_n;
    double cell_rad = h / std::sqrt(2.0);
    double min_val = 1e300;
    for (int i = 0; i < grid_n; ++i) {
        double x = z0.real() - r + (i + 0.5) * h;
        for (int j = 0; j < grid_n; ++j) {
            double y = z0.imag() - r + (j + 0.5) * h;
            if ((x - z0.real()) * (x - z0.real()) + (y - z0.imag()) * (y - z0.imag()) > (r + cell_rad) * (r + cell_rad))
                continue;
            cd w(x, y);
            cd v0 = M[0][0] * w + M[0][1];
            cd v1 = M[1][0] * w + M[1][1];
            double ratio = std::hypot(std::abs(v0), std::abs(v1)) / std::hypot(std::abs(w), 1.0);
            min_val = std::min(min_val, ratio);
        }
    }
    return min_val - frob * cell_rad;
}

static std::vector<int> canonical_word(const std::vector<int>& w) {
    int m = static_cast<int>(w.size());
    std::vector<int> best = w;
    for (int neg = 0; neg < 2; ++neg) {
        std::vector<int> base(m);
        for (int i = 0; i < m; ++i) base[i] = neg ? -w[i] : w[i];
        for (int rev = 0; rev < 2; ++rev) {
            std::vector<int> seq = base;
            if (rev) std::reverse(seq.begin(), seq.end());
            for (int s = 0; s < m; ++s) {
                std::vector<int> rot(m);
                for (int i = 0; i < m; ++i) rot[i] = seq[(s + i) % m];
                if (rot < best) best = rot;
            }
        }
    }
    return best;
}

int main() {
    std::cout << std::setprecision(15);

    // 1. Theorem 1 Schur complement across palindromes n=2..7 and periodic words
    std::vector<std::vector<int>> palins = {
        {}, {1}, {-1}, {1, 1}, {-1, -1}, {1, -1, 1}, {-1, 1, -1},
        {1, 1, 1, 1}, {1, -1, -1, 1}, {1, 1, -1, 1, 1}, {-1, 1, 1, 1, -1}
    };
    std::vector<std::vector<int>> bwords = {{1}, {-1}, {1, -1}, {1, 1, -1}, {1, -1, -1, 1}};
    cd lam_test(1.37, 0.42);
    double t1_max = 0.0;
    int t1_cases = 0;
    for (const auto& u : palins) {
        for (const auto& b : bwords) {
            double e = check_schur_periodic(u, b, lam_test);
            t1_max = std::max(t1_max, e);
            ++t1_cases;
        }
    }
    // Check negative control: non-palindrome u = (1, -1, -1) MUST fail!
    double t1_neg = check_schur_periodic({1, -1, -1}, {1}, lam_test);
    if (t1_max > 1e-11 || t1_neg < 1e-2) {
        std::cerr << "T1 FAIL max=" << t1_max << " neg=" << t1_neg << "\n";
        return 1;
    }

    // Check exact Lemma 5.1 (1509.00791) degree-18 palindrome and newly certified degree-19 palindrome
    auto p_18_u = std::vector<int>{1,-1,1,1,1,-1,1,-1,-1,1,-1,1,1,1,-1,1};
    for (size_t i = 0; i < p_18_u.size(); ++i) {
        if (p_18_u[i] != p_18_u[p_18_u.size() - 1 - i]) throw std::runtime_error("deg18 not palindrome");
    }
    auto p18 = p_poly_S(p_18_u);
    std::vector<int64_t> p18_expected = {1,0,-4,0,5,0,-4,0,7,0,-8,0,6,0,-4,0,1,0,0};
    if (p18 != p18_expected) {
        std::cerr << "T4 FAIL deg18 polynomial mismatch\n";
        return 1;
    }
    // Interval IVT + derivative certification of deg-18 attracting fixed point in [1.215, 1.216]
    auto f18 = p18;
    f18[f18.size() - 2] -= 1; // p(x) - x
    auto fl = eval_poly_and_deriv_iv(f18, Iv::point(1.215)).first;
    auto fh = eval_poly_and_deriv_iv(f18, Iv::point(1.216)).first;
    auto d18 = eval_poly_and_deriv_iv(p18, {1.215, 1.216}).second;
    auto fl_t = eval_poly_and_deriv_iv(f18, Iv::point(1.21544)).first;
    auto fh_t = eval_poly_and_deriv_iv(f18, Iv::point(1.215441)).first;
    auto d18_t = eval_poly_and_deriv_iv(p18, {1.21544, 1.215441}).second;
    bool deg18_ok = ((fl_t.hi < 0.0 && fh_t.lo > 0.0) || (fl_t.lo > 0.0 && fh_t.hi < 0.0))
                    && std::max(std::abs(d18_t.lo), std::abs(d18_t.hi)) < 0.99;
    if (!deg18_ok) {
        std::cerr << "T4 FAIL deg18 IVT fl_t=[" << fl_t.lo << "," << fl_t.hi << "] fh_t=["
                  << fh_t.lo << "," << fh_t.hi << "] d=[" << d18_t.lo << "," << d18_t.hi << "]\n";
        return 1;
    }

    // Newly certified degree-19 palindrome (1509.00791 p.23 uncertified remark)
    auto p_19_u = std::vector<int>{1,-1,1,1,1,-1,1,1,1,1,1,-1,1,1,1,-1,1};
    for (size_t i = 0; i < p_19_u.size(); ++i) {
        if (p_19_u[i] != p_19_u[p_19_u.size() - 1 - i]) throw std::runtime_error("deg19 not palindrome");
    }
    auto p19 = p_poly_S(p_19_u);
    auto f19 = p19;
    f19[f19.size() - 2] -= 1;
    auto f19l = eval_poly_and_deriv_iv(f19, Iv::point(1.1560848)).first;
    auto f19h = eval_poly_and_deriv_iv(f19, Iv::point(1.1560850)).first;
    auto d19 = eval_poly_and_deriv_iv(p19, {1.1560848, 1.1560850}).second;
    bool deg19_ok = ((f19l.hi < 0.0 && f19h.lo > 0.0) || (f19l.lo > 0.0 && f19h.hi < 0.0))
                    && std::max(std::abs(d19.lo), std::abs(d19.hi)) < 0.99;
    if (!deg19_ok) {
        std::cerr << "T4 FAIL deg19 IVT f19l=[" << f19l.lo << "," << f19l.hi << "] f19h=["
                  << f19h.lo << "," << f19h.hi << "] d=[" << d19.lo << "," << d19.hi << "]\n";
        return 1;
    }

    // 2. Theorem 2 cross-ratio trace identity & spliced-vector residual identity
    std::vector<int> u2 = {1, -1}, v2 = {1, 1, -1};
    cd z2(1.85, 0.72);
    Mat2 Mu = transfer_word(z2, u2), Mv = transfer_word(z2, v2);
    auto [lp, lm] = eigvals2(Mu);
    auto [mp, mm] = eigvals2(Mv);
    auto up = eigvec2(Mu, lp), um = eigvec2(Mu, lm);
    auto vp = eigvec2(Mv, mp), vm = eigvec2(Mv, mm);
    cd cp = -det2(up, vm) * det2(um, vp) / (det2(up, um) * det2(vp, vm));
    cd cm = det2(up, vp) * det2(um, vm) / (det2(up, um) * det2(vp, vm));
    double t2_max = std::abs(cp + cm - cd(1, 0));
    for (int p = 1; p <= 4; ++p) {
        for (int q = 1; q <= 4; ++q) {
            cd lhs = mat_trace(mat_mul(mat_pow(Mu, p), mat_pow(Mv, q)));
            cd rhs = cp * (std::pow(lp, p) * std::pow(mp, q) + std::pow(lm, p) * std::pow(mm, q))
                   + cm * (std::pow(lp, p) * std::pow(mm, q) + std::pow(lm, p) * std::pow(mp, q));
            t2_max = std::max(t2_max, std::abs(lhs - rhs) / std::max(1.0, std::abs(lhs)));
        }
    }
    if (t2_max > 1e-12) {
        std::cerr << "T2 FAIL trace identity err=" << t2_max << "\n";
        return 1;
    }

    // Theorem 2C spliced-vector identity at z = 2.5 + 0.5i with u={1}, v={-1}
    cd z_sp(2.5, 0.5);
    Mat2 Mus = transfer_word(z_sp, {1}), Mvs = transfer_word(z_sp, {-1});
    auto [lps, lms] = eigvals2(Mus);
    auto [mps, mms] = eigvals2(Mvs);
    auto xi = eigvec2(Mus, lps);
    auto eta = eigvec2(Mvs, mms);
    cd ip = std::conj(xi[0]) * eta[0] + std::conj(xi[1]) * eta[1];
    if (std::abs(ip) > 0) {
        cd ph = std::conj(ip) / std::abs(ip);
        eta[0] *= ph; eta[1] *= ph;
    }
    double d_proj = std::hypot(std::abs(xi[0] - eta[0]), std::abs(xi[1] - eta[1]));
    // Build spliced chain on [-12, 12]
    const int H = 12;
    std::vector<cd> psiL(H + 2), psiR(H + 2);
    // psiL[k] stores site -k (k=0..H+1); start with (psiL_1, psiL_0) = xi
    cd vec0 = xi[0], vec1 = xi[1];
    psiL[0] = vec1; // site 0
    for (int k = 1; k <= H + 1; ++k) {
        // T(+1)^{-1} = [[0, 1], [-1, z]]
        cd nv0 = vec1;
        cd nv1 = -vec0 + z_sp * vec1;
        vec0 = nv0; vec1 = nv1;
        psiL[k] = vec1;
    }
    vec0 = eta[0]; vec1 = eta[1];
    psiR[1] = vec0; // site 1
    for (int k = 2; k <= H + 1; ++k) {
        // T(-1) = [[z, 1], [1, 0]]
        cd nv0 = z_sp * vec0 + vec1;
        cd nv1 = vec0;
        vec0 = nv0; vec1 = nv1;
        psiR[k] = vec0;
    }
    auto get_psi = [&](int j) { return (j <= 0) ? psiL[-j] : psiR[j]; };
    double res2 = 0.0;
    for (int j = -H + 1; j <= H - 1; ++j) {
        int bj = (j <= 0) ? 1 : -1;
        cd r = get_psi(j + 1) + cd(bj, 0) * get_psi(j - 1) - z_sp * get_psi(j);
        res2 += std::norm(r);
    }
    double res_err = std::abs(std::sqrt(res2) - d_proj);
    if (res_err > 1e-12) {
        std::cerr << "T2C FAIL spliced mismatch=" << res_err << "\n";
        return 1;
    }

    // 3. Theorem 3 multicone check at z = 1.05 + 1.05i (Wait: outside diamond; also test z = 2.5!)
    cd z_cone(2.5, 0.0);
    // Forward cone C = {|w| >= 1.5} (invert via u = 1/w -> |u| <= 2/3)
    // Test z = 2.5 directly via single-disk contraction on u = 1/w in |u| <= 0.6!
    cd fc_p, fc_m; double fr_p, fr_m;
    // In u = 1/w coords, g_b(u) = 1 / (z - b*u) = M_inv_coord = [[0, 1], [-b, z]]
    Mat2 Gp{{{cd(0,0), cd(1,0)}, {cd(-1,0), z_cone}}};
    Mat2 Gm{{{cd(0,0), cd(1,0)}, {cd(1,0), z_cone}}};
    bool mc_p = mobius_disk_image(Gp, cd(0,0), 0.6, fc_p, fr_p);
    bool mc_m = mobius_disk_image(Gm, cd(0,0), 0.6, fc_m, fr_m);
    double mu_p = certified_min_expansion(transfer_bond(z_cone, 1), cd(0,0), 0.0, 1); // placeholder replaced below
    (void)mu_p;
    // Check expansion on C = {|w| >= 1/0.6} using u = 1/w (|u| <= 0.6) and S = [[0,1],[1,0]] (unitary!):
    // T_b S [u, 1]^T = T_b [1, u]^T = [z - b*u, 1]^T = [[-b, z], [0, 1]] [u, 1]^T.
    Mat2 Sp{{{cd(-1,0), z_cone}, {cd(0,0), cd(1,0)}}};
    Mat2 Sm{{{cd(1,0), z_cone}, {cd(0,0), cd(1,0)}}};
    double exp_p = certified_min_expansion(Sp, cd(0,0), 0.6, 80);
    double exp_m = certified_min_expansion(Sm, cd(0,0), 0.6, 80);
    // Backward cone C' = |w| <= 0.6 under T_b^{-1} = [[0,1],[-b, b*z]]
    Mat2 Tp_inv{{{cd(0,0), cd(1,0)}, {cd(-1,0), z_cone}}};
    Mat2 Tm_inv{{{cd(0,0), cd(1,0)}, {cd(1,0), -z_cone}}};
    double bexp_p = certified_min_expansion(Tp_inv, cd(0,0), 0.6, 80);
    double bexp_m = certified_min_expansion(Tm_inv, cd(0,0), 0.6, 80);
    bool t3_ok = mc_p && mc_m && (std::abs(fc_p) + fr_p < 0.6) && (std::abs(fc_m) + fr_m < 0.6)
                 && (exp_p > 1.0) && (exp_m > 1.0) && (bexp_p > 1.0) && (bexp_m > 1.0);
    if (!t3_ok) {
        std::cerr << "T3 FAIL cone check at z=2.5\n";
        return 1;
    }

    // 4. Canonical orbit counts for m = 1..12 (independent C++17 check!)
    std::vector<size_t> orb_counts;
    for (int m = 1; m <= 12; ++m) {
        std::set<std::vector<int>> orbs;
        int total = 1 << m;
        for (int mask = 0; mask < total; ++mask) {
            std::vector<int> w(m);
            for (int i = 0; i < m; ++i) w[i] = ((mask >> i) & 1) ? 1 : -1;
            orbs.insert(canonical_word(w));
        }
        orb_counts.push_back(orbs.size());
    }

    std::cout << "{\n"
              << "  \"status\": \"PASS\",\n"
              << "  \"t1_cases\": " << t1_cases << ",\n"
              << "  \"t1_max_err\": " << t1_max << ",\n"
              << "  \"t1_neg_ctrl_nonpal_err\": " << t1_neg << ",\n"
              << "  \"t2_trace_max_rel_err\": " << t2_max << ",\n"
              << "  \"t2c_spliced_err\": " << res_err << ",\n"
              << "  \"t2c_d_proj\": " << d_proj << ",\n"
              << "  \"t3_z2p5_fwd_max_rad\": " << std::max(std::abs(fc_p) + fr_p, std::abs(fc_m) + fr_m) << ",\n"
              << "  \"t3_z2p5_min_fwd_exp\": " << std::min(exp_p, exp_m) << ",\n"
              << "  \"t3_z2p5_min_bwd_exp\": " << std::min(bexp_p, bexp_m) << ",\n"
              << "  \"t4_deg18_iv_f_lo\": [" << fl_t.lo << ", " << fl_t.hi << "],\n"
              << "  \"t4_deg18_iv_f_hi\": [" << fh_t.lo << ", " << fh_t.hi << "],\n"
              << "  \"t4_deg18_deriv_iv\": [" << d18_t.lo << ", " << d18_t.hi << "],\n"
              << "  \"t4_deg18_coarse_f_lo\": [" << fl.lo << ", " << fl.hi << "],\n"
              << "  \"t4_deg18_coarse_f_hi\": [" << fh.lo << ", " << fh.hi << "],\n"
              << "  \"t4_deg18_coarse_deriv_iv\": [" << d18.lo << ", " << d18.hi << "],\n"
              << "  \"t4_deg19_iv_f_lo\": [" << f19l.lo << ", " << f19l.hi << "],\n"
              << "  \"t4_deg19_iv_f_hi\": [" << f19h.lo << ", " << f19h.hi << "],\n"
              << "  \"t4_deg19_deriv_iv\": [" << d19.lo << ", " << d19.hi << "],\n"
              << "  \"orbit_counts_m1_12\": [";
    for (size_t i = 0; i < orb_counts.size(); ++i) {
        std::cout << orb_counts[i] << (i + 1 < orb_counts.size() ? ", " : "");
    }
    std::cout << "]\n}\n";
    return 0;
}
