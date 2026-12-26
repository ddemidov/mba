#ifndef MBA_MBA_HPP
#define MBA_MBA_HPP

/*
The MIT License

Copyright (c) 2015 Denis Demidov <dennis.demidov@gmail.com>

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.  IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
THE SOFTWARE.
*/

/**
 * \file   mba/mba.hpp
 * \author Denis Demidov <dennis.demidov@gmail.com>
 * \brief  Multilevel B-spline interpolation.
 */

#include <iostream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <array>
#include <map>
#include <list>
#include <memory>
#include <algorithm>
#include <numeric>
#include <functional>
#include <type_traits>
#include <utility>
#include <iterator>
#include <stdexcept>

#include <cmath>
#include <cassert>

namespace mba {

using std::ptrdiff_t;
using std::size_t;

template <int N>
using point = std::array<double, N>;

template <int N>
using index = std::array<size_t, N>;

namespace detail {

const int32_t initial_tag = 42000;
const int32_t dense_tag   = 42001;
const int32_t sparse_tag  = 42002;

template <class Cond, class Msg>
void precondition(const Cond &cond, const Msg &msg) {
    if (!static_cast<bool>(cond)) throw std::runtime_error(msg);
}

// Compile-time N^M
template <size_t N, size_t M>
struct power : std::integral_constant<size_t, N * power<N, M-1>::value> {};

template <size_t N>
struct power<N, 0> : std::integral_constant<size_t, 1> {};

// N-dimensional dense matrix
template <class T, int N>
class multi_array {
    static_assert(N > 0, "Wrong number of dimensions");

    public:
        multi_array() {}

        multi_array(index<N> n) {
            init(n);
        }

        void resize(index<N> n) {
            init(n);
        }

        size_t size() const {
            return buf.size();
        }

        T operator()(index<N> i) const {
            return buf[idx(i)];
        }

        T& operator()(index<N> i) {
            return buf[idx(i)];
        }

        T operator[](size_t i) const {
            return buf[i];
        }

        T& operator[](size_t i) {
            return buf[i];
        }

        const T* data() const {
            return buf.data();
        }

        T* data() {
            return buf.data();
        }

        size_t stride_at(unsigned d) const {
            return static_cast<size_t>(stride[d]);
        }

        size_t base_index(const index<N> &i, size_t extent) const {
            size_t p = 0;
            for(int d = 0; d < N; ++d) {
#ifndef NDEBUG
                if (i[d] >= static_cast<size_t>(sizes[d]) ||
                    i[d] + extent > static_cast<size_t>(sizes[d]))
                    throw std::out_of_range("Index is out of range in mba::multi_array");
#else
                (void)extent;
#endif
                p += static_cast<size_t>(stride[d]) * i[d];
            }
            return p;
        }

        void read(std::ifstream &f) {
            precondition(static_cast<bool>(f.read((char*)sizes.data(), sizeof(sizes))), "file i/o error");
            precondition(static_cast<bool>(f.read((char*)stride.data(), sizeof(stride))), "file i/o error");

            size_t n = 1;
            for (size_t i = 0; i < N; ++i) n *= sizes[i];

            buf.resize(n);
            precondition(static_cast<bool>(f.read((char*)buf.data(), sizeof(T) * n)), "file i/o error");
        }

        void write(std::ofstream &f) const {
            precondition(static_cast<bool>(f.write((char*)sizes.data(), sizeof(sizes))), "file i/o error");
            precondition(static_cast<bool>(f.write((char*)stride.data(), sizeof(stride))), "file i/o error");
            precondition(static_cast<bool>(f.write((char*)buf.data(), sizeof(T) * buf.size())), "file i/o error");
        }
    private:
        std::array<int, N> sizes;
        std::array<int, N> stride;
        std::vector<T>  buf;

        void init(index<N> n) {
            size_t s = 1;

            for(int d = N-1; d >= 0; --d) {
                sizes[d] = n[d];
                stride[d] = s;
                s *= n[d];
            }

            buf.resize(s);
        }

        size_t idx(index<N> i) const {
            size_t p = 0;
            for(int d = 0; d < N; ++d) {
#ifndef NDEBUG
                if (i[d] < 0 || i[d] >= sizes[d])
                    throw std::out_of_range("Index is out of range in mba::multi_array");
#endif
                p += stride[d] * i[d];
            }
            return p;
        }
};

/// N-dimensional grid iterator (nested loop with variable depth).
template <unsigned NDim>
class grid_iterator {
    public:
        explicit grid_iterator(const index<NDim> &dims)
            : N(dims), i{0}, done(i == N), idx(0) { }

        explicit grid_iterator(size_t dim) : i{0}, idx(0), done(dim == 0) {
            for(auto &v : N)  v = dim;
        }

        size_t operator[](size_t d) const {
            return i[d];
        }

        const index<NDim>& operator*() const {
            return i;
        }

        size_t position() const {
            return idx;
        }

        grid_iterator& operator++() {
            done = true;
            for(size_t d = NDim; d--; ) {
                if (++i[d] < N[d]) {
                    done = false;
                    break;
                }
                i[d] = 0;
            }

            ++idx;

            return *this;
        }

        operator bool() const { return !done; }

    private:
        index<NDim> N, i;
        bool  done;
        size_t idx;
};

template <class I, class F>
struct transform_iterator {
    typedef typename I::iterator_category iterator_category;
    typedef ptrdiff_t difference_type;
    typedef size_t size_type;
    typedef decltype(std::declval<F>()(*std::declval<I>())) value_type;
    typedef value_type* pointer;
    typedef value_type& reference;

    I i;
    F f;

    transform_iterator(I i, F f) : i(i), f(f) {}
    transform_iterator(const transform_iterator &other) : i(other.i), f(other.f) {}

    auto operator*() const -> decltype(f(*i)) {
        return f(*i);
    }

    transform_iterator& operator++() {
        ++i;
        return *this;
    }

    bool operator!=(const transform_iterator &other) const {
        return i != other.i;
    }

    ptrdiff_t operator-(const transform_iterator &other) const {
        return i - other.i;
    }
};

template <class I, class F>
transform_iterator<I, F> make_transform_iterator(I i, F f) {
    return transform_iterator<I, F>(i, f);
}

template <typename T, size_t N>
std::array<T, N> operator+(std::array<T, N> a, const std::array<T, N> &b) {
    for(size_t i = 0; i < N; ++i) a[i] += b[i];
    return a;
}

template <typename T, size_t N, typename C>
std::array<T, N> operator-(std::array<T, N> a, C b) {
    for(auto &v : a) v -= b;
    return a;
}

template <typename T, size_t N, typename C>
std::array<T, N> operator*(std::array<T, N> a, C b) {
    for(auto &v : a) v *= b;
    return a;
}

// Value of k-th B-Spline basic function at t.
inline double Bspline(size_t k, double t) {
    assert(0 <= t && t < 1);
    assert(k < 4);

    switch (k) {
        case 0:
            return (t * (t * (-t + 3) - 3) + 1) / 6;
        case 1:
            return (t * t * (3 * t - 6) + 4) / 6;
        case 2:
            return (t * (t * (-3 * t + 3) + 3) + 1) / 6;
        case 3:
            return t * t * t / 6;
        default:
            return 0;
    }
}

// Evaluate all 4 cubic B-Spline basis functions at t at once.
inline void Bspline4(double t, double out[4]) {
    assert(0 <= t && t < 1);
    const double t2 = t * t;
    out[0] = (t * (t * (-t + 3.0) - 3.0) + 1.0) / 6.0;
    out[1] = (t2 * (3.0 * t - 6.0) + 4.0) / 6.0;
    out[2] = (t * (t * (-3.0 * t + 3.0) + 3.0) + 1.0) / 6.0;
    out[3] = (t2 * t) / 6.0;
}

template <unsigned Dim, unsigned NDim, bool IsLast = (Dim + 1 == NDim)>
struct stencil_ops {
    static inline void eval(const double *phi, const size_t *strides,
                            const double b[][4], double w_prefix, double &f) {
        const size_t st = strides[Dim];
        for (unsigned k = 0; k < 4; ++k) {
            stencil_ops<Dim + 1, NDim>::eval(
                    phi + k * st, strides, b, w_prefix * b[Dim][k], f);
        }
    }

    static inline void weights(const double b[][4], double w_prefix,
                               double *&w_out, double &sum_w2) {
        for (unsigned k = 0; k < 4; ++k) {
            stencil_ops<Dim + 1, NDim>::weights(
                    b, w_prefix * b[Dim][k], w_out, sum_w2);
        }
    }

    static inline void scatter(double *delta, double *omega, const size_t *strides,
                               const double *&w_in, double v, double sum_w2) {
        const size_t st = strides[Dim];
        for (unsigned k = 0; k < 4; ++k) {
            stencil_ops<Dim + 1, NDim>::scatter(
                    delta + k * st, omega + k * st, strides, w_in, v, sum_w2);
        }
    }
};

template <unsigned Dim, unsigned NDim>
struct stencil_ops<Dim, NDim, true> {
    static inline void eval(const double *phi, const size_t *,
                            const double b[][4], double w_prefix, double &f) {
        const double *bl = b[Dim];
        f += (w_prefix * bl[0]) * phi[0];
        f += (w_prefix * bl[1]) * phi[1];
        f += (w_prefix * bl[2]) * phi[2];
        f += (w_prefix * bl[3]) * phi[3];
    }

    static inline void weights(const double b[][4], double w_prefix,
                               double *&w_out, double &sum_w2) {
        const double *bl = b[Dim];
        const double w0 = w_prefix * bl[0];
        const double w1 = w_prefix * bl[1];
        const double w2 = w_prefix * bl[2];
        const double w3 = w_prefix * bl[3];
        w_out[0] = w0;
        w_out[1] = w1;
        w_out[2] = w2;
        w_out[3] = w3;
        sum_w2 += w0 * w0;
        sum_w2 += w1 * w1;
        sum_w2 += w2 * w2;
        sum_w2 += w3 * w3;
        w_out += 4;
    }

    static inline void scatter(double *delta, double *omega, const size_t *,
                               const double *&w_in, double v, double sum_w2) {
        for (unsigned k = 0; k < 4; ++k) {
            const double w1  = w_in[k];
            const double w2  = w1 * w1;
            const double phi = v * w1 / sum_w2;
            delta[k] += w2 * phi;
            omega[k] += w2;
        }
        w_in += 4;
    }
};

// Checks if p is between lo and hi
template <typename T, size_t N>
bool boxed(const std::array<T,N> &lo, const std::array<T,N> &p, const std::array<T,N> &hi) {
    for(unsigned i = 0; i < N; ++i) {
        if (p[i] < lo[i] || p[i] > hi[i]) return false;
    }
    return true;
}

inline double safe_divide(double a, double b) {
    return b == 0.0 ? 0.0 : a / b;
}

template <unsigned NDim>
class control_lattice {
    public:
        virtual ~control_lattice() {}

        virtual double operator()(const point<NDim> &p) const = 0;

        virtual void report(std::ostream&) const = 0;
        virtual int32_t tag() const = 0;
        virtual void write(std::ofstream&) const = 0;

        template <class CooIter, class ValIter>
        double residual(CooIter coo_begin, CooIter coo_end, ValIter val_begin) const {
            double res = 0.0;

            CooIter p = coo_begin;
            ValIter v = val_begin;

            for(; p != coo_end; ++p, ++v) {
                (*v) -= (*this)(*p);
                res = std::max(res, std::abs(*v));
            }

            return res;
        }
};

template <unsigned NDim>
class initial_approximation : public control_lattice<NDim> {
    public:
        initial_approximation(std::function<double(const point<NDim>&)> f)
            : f(f) {}

        double operator()(const point<NDim> &p) const {
            return f(p);
        }

        void report(std::ostream &os) const {
            os << "initial approximation";
        }

        int32_t tag() const {
            return detail::initial_tag;
        }

        void write(std::ofstream&) const {}
    private:
        std::function<double(const point<NDim>&)> f;
};

template <unsigned NDim>
class control_lattice_dense : public control_lattice<NDim> {
    public:
        template <class CooIter, class ValIter>
        control_lattice_dense(
                const point<NDim> &coo_min, const point<NDim> &coo_max, index<NDim> grid_size,
                CooIter coo_begin, CooIter coo_end, ValIter val_begin
                ) : cmin(coo_min), cmax(coo_max), grid(grid_size)
        {
            static_assert(
                    std::is_same<
                        typename std::iterator_traits<CooIter>::iterator_category,
                        std::random_access_iterator_tag
                        >::value,
                    "CooIter should be a random access iterator");
            static_assert(
                    std::is_same<
                        typename std::iterator_traits<ValIter>::iterator_category,
                        std::random_access_iterator_tag
                        >::value,
                    "ValIter should be a random access iterator");

            for(unsigned i = 0; i < NDim; ++i) {
                hinv[i] = (grid[i] - 1) / (cmax[i] - cmin[i]);
                cmin[i] -= 1 / hinv[i];
                grid[i] += 2;
            }

            multi_array<double, NDim> delta(grid);
            multi_array<double, NDim> omega(grid);

            std::fill(delta.data(), delta.data() + delta.size(), 0.0);
            std::fill(omega.data(), omega.data() + omega.size(), 0.0);

            phi.resize(grid);
            std::fill(phi.data(), phi.data() + phi.size(), 0.0);

            ptrdiff_t n = std::distance(coo_begin, coo_end);
            size_t    m = phi.size();

            size_t strides[NDim];
            for(unsigned d = 0; d < NDim; ++d) strides[d] = delta.stride_at(d);

#ifdef _OPENMP
#pragma omp parallel
            {
                multi_array<double, NDim> t_delta(grid);
                multi_array<double, NDim> t_omega(grid);

                std::fill(t_delta.data(), t_delta.data() + t_delta.size(), 0.0);
                std::fill(t_omega.data(), t_omega.data() + t_omega.size(), 0.0);

                double *td = t_delta.data();
                double *to = t_omega.data();

#pragma omp for
                for(ptrdiff_t l = 0; l < n; ++l) {
                    auto p = coo_begin[l];
                    auto v = val_begin[l];

                    if (!boxed(coo_min, p, coo_max)) continue;

                    index<NDim> i;
                    double b[NDim][4];

                    for(unsigned d = 0; d < NDim; ++d) {
                        double u = (p[d] - cmin[d]) * hinv[d];
                        double fu = floor(u);
                        i[d] = static_cast<size_t>(static_cast<ptrdiff_t>(fu) - 1);
                        Bspline4(u - fu, b[d]);
                    }

                    std::array< double, power<4, NDim>::value > w;
                    double *w_out = w.data();
                    double sum_w2 = 0.0;
                    stencil_ops<0, NDim>::weights(b, 1.0, w_out, sum_w2);

                    size_t base = t_delta.base_index(i, 4);
                    const double *w_in = w.data();
                    stencil_ops<0, NDim>::scatter(td + base, to + base, strides, w_in, v, sum_w2);
                }

                {
                    for(ptrdiff_t i = 0; i < static_cast<ptrdiff_t>(m); ++i) {
#pragma omp atomic
                        delta[i] += t_delta[i];
#pragma omp atomic
                        omega[i] += t_omega[i];
                    }
                }
            }
#else
            {
                double *td = delta.data();
                double *to = omega.data();

                for(ptrdiff_t l = 0; l < n; ++l) {
                    auto p = coo_begin[l];
                    auto v = val_begin[l];

                    if (!boxed(coo_min, p, coo_max)) continue;

                    index<NDim> i;
                    double b[NDim][4];

                    for(unsigned d = 0; d < NDim; ++d) {
                        double u = (p[d] - cmin[d]) * hinv[d];
                        double fu = floor(u);
                        i[d] = static_cast<size_t>(static_cast<ptrdiff_t>(fu) - 1);
                        Bspline4(u - fu, b[d]);
                    }

                    std::array< double, power<4, NDim>::value > w;
                    double *w_out = w.data();
                    double sum_w2 = 0.0;
                    stencil_ops<0, NDim>::weights(b, 1.0, w_out, sum_w2);

                    size_t base = delta.base_index(i, 4);
                    const double *w_in = w.data();
                    stencil_ops<0, NDim>::scatter(td + base, to + base, strides, w_in, v, sum_w2);
                }
            }
#endif

            for(ptrdiff_t i = 0; i < static_cast<ptrdiff_t>(m); ++i) {
                phi[i] = safe_divide(delta[i], omega[i]);
            }
        }

        control_lattice_dense(std::ifstream &f) {
            precondition(static_cast<bool>(f.read((char*)cmin.data(), sizeof(cmin))), "file i/o error");
            precondition(static_cast<bool>(f.read((char*)cmax.data(), sizeof(cmax))), "file i/o error");
            precondition(static_cast<bool>(f.read((char*)hinv.data(), sizeof(hinv))), "file i/o error");
            precondition(static_cast<bool>(f.read((char*)grid.data(), sizeof(grid))), "file i/o error");

            phi.read(f);
        }

        void write(std::ofstream &f) const {
            precondition(static_cast<bool>(f.write((char*)cmin.data(), sizeof(cmin))), "file i/o error");
            precondition(static_cast<bool>(f.write((char*)cmax.data(), sizeof(cmax))), "file i/o error");
            precondition(static_cast<bool>(f.write((char*)hinv.data(), sizeof(hinv))), "file i/o error");
            precondition(static_cast<bool>(f.write((char*)grid.data(), sizeof(grid))), "file i/o error");

            phi.write(f);
        }

        int32_t tag() const {
            return detail::dense_tag;
        }

        double operator()(const point<NDim> &p) const {
            index<NDim> i;
            double b[NDim][4];
            size_t strides[NDim];

            for(unsigned d = 0; d < NDim; ++d) {
                double u = (p[d] - cmin[d]) * hinv[d];
                double fu = floor(u);
                i[d] = static_cast<size_t>(static_cast<ptrdiff_t>(fu) - 1);
                Bspline4(u - fu, b[d]);
                strides[d] = phi.stride_at(d);
            }

            size_t base = phi.base_index(i, 4);
            double f = 0.0;
            stencil_ops<0, NDim>::eval(phi.data() + base, strides, b, 1.0, f);

            return f;
        }

        void report(std::ostream &os) const {
            std::ios_base::fmtflags ff(os.flags());
            auto fp = os.precision();

            os << "dense  [" << grid[0];
            for(unsigned i = 1; i < NDim; ++i)
                os << ", " << grid[i];
            os << "] (" << phi.size() * sizeof(double) << " bytes)";

            os.flags(ff);
            os.precision(fp);
        }

        void append_refined(const control_lattice_dense &r) {
            static const std::array<double, 5> s = {
                0.125, 0.500, 0.750, 0.500, 0.125
            };

            for(grid_iterator<NDim> i(r.grid); i; ++i) {
                double f = r.phi(*i);

                if (f == 0.0) continue;

                for(grid_iterator<NDim> d(5); d; ++d) {
                    index<NDim> j;
                    bool skip = false;
                    for(unsigned k = 0; k < NDim; ++k) {
                        j[k] = 2 * i[k] + d[k] - 3;
                        if (j[k] >= grid[k]) {
                            skip = true;
                            break;
                        }
                    }

                    if (skip) continue;

                    double c = 1.0;
                    for(unsigned k = 0; k < NDim; ++k) c *= s[d[k]];

                    phi(j) += f * c;
                }
            }
        }

        double fill_ratio() const {
            size_t total    = phi.size();
            size_t nonzeros = total - std::count(phi.data(), phi.data() + total, 0.0);

            return static_cast<double>(nonzeros) / total;
        }
    private:
        point<NDim> cmin, cmax, hinv;
        index<NDim> grid;

        multi_array<double, NDim> phi;
};

template <unsigned NDim>
class control_lattice_sparse : public control_lattice<NDim> {
    public:
        template <class CooIter, class ValIter>
        control_lattice_sparse(
                const point<NDim> &coo_min, const point<NDim> &coo_max, index<NDim> grid_size,
                CooIter coo_begin, CooIter coo_end, ValIter val_begin
                ) : cmin(coo_min), cmax(coo_max), grid(grid_size)
        {
            for(unsigned i = 0; i < NDim; ++i) {
                hinv[i] = (grid[i] - 1) / (cmax[i] - cmin[i]);
                cmin[i] -= 1 / hinv[i];
                grid[i] += 2;
            }

            std::map<index<NDim>, two_doubles> dw;

            CooIter p = coo_begin;
            ValIter v = val_begin;

            for(; p != coo_end; ++p, ++v) {
                if (!boxed(coo_min, *p, coo_max)) continue;

                index<NDim> i;
                double b[NDim][4];

                for(unsigned d = 0; d < NDim; ++d) {
                    double u = ((*p)[d] - cmin[d]) * hinv[d];
                    double fu = floor(u);
                    i[d] = static_cast<size_t>(static_cast<ptrdiff_t>(fu) - 1);
                    Bspline4(u - fu, b[d]);
                }

                std::array< double, power<4, NDim>::value > w;
                double *w_out = w.data();
                double sum_w2 = 0.0;
                stencil_ops<0, NDim>::weights(b, 1.0, w_out, sum_w2);

                for(grid_iterator<NDim> d(4); d; ++d) {
                    double w1  = w[d.position()];
                    double w2  = w1 * w1;
                    double phi = (*v) * w1 / sum_w2;

                    two_doubles delta_omega = {w2 * phi, w2};

                    append(dw[i + (*d)], delta_omega);
                }
            }

            phi.insert(
                    detail::make_transform_iterator(dw.begin(), delta_over_omega),
                    detail::make_transform_iterator(dw.end(),   delta_over_omega));
        }

        control_lattice_sparse(std::ifstream &f) {
            precondition(static_cast<bool>(f.read((char*)cmin.data(), sizeof(cmin))), "file i/o error");
            precondition(static_cast<bool>(f.read((char*)cmax.data(), sizeof(cmax))), "file i/o error");
            precondition(static_cast<bool>(f.read((char*)hinv.data(), sizeof(hinv))), "file i/o error");
            precondition(static_cast<bool>(f.read((char*)grid.data(), sizeof(grid))), "file i/o error");

            size_t n;
            typename sparse_grid::value_type v;

            precondition(static_cast<bool>(f.read((char*)&n, sizeof(n))), "file i/o error");
            for (size_t i = 0; i < n; ++i) {
                precondition(static_cast<bool>(f.read((char*)&v, sizeof(v))), "file i/o error");
                phi.insert(phi.end(), v);
            }
        }

        void write(std::ofstream &f) const {
            precondition(static_cast<bool>(f.write((char*)cmin.data(), sizeof(cmin))), "file i/o error");
            precondition(static_cast<bool>(f.write((char*)cmax.data(), sizeof(cmax))), "file i/o error");
            precondition(static_cast<bool>(f.write((char*)hinv.data(), sizeof(hinv))), "file i/o error");
            precondition(static_cast<bool>(f.write((char*)grid.data(), sizeof(grid))), "file i/o error");

            size_t n = phi.size();
            precondition(static_cast<bool>(f.write((char*)&n, sizeof(n))), "file i/o error");
            for (auto &p : phi) {
                precondition(static_cast<bool>(f.write((char*)&p, sizeof(p))), "file i/o error");
            }
        }

        int32_t tag() const {
            return detail::sparse_tag;
        }

        double operator()(const point<NDim> &p) const {
            index<NDim> i;
            double b[NDim][4];

            for(unsigned d = 0; d < NDim; ++d) {
                double u = (p[d] - cmin[d]) * hinv[d];
                double fu = floor(u);
                i[d] = static_cast<size_t>(static_cast<ptrdiff_t>(fu) - 1);
                Bspline4(u - fu, b[d]);
            }

            double f = 0;

            for(grid_iterator<NDim> d(4); d; ++d) {
                double w = 1.0;
                for(unsigned k = 0; k < NDim; ++k) w *= b[k][d[k]];

                f += w * get_phi(i + (*d));
            }

            return f;
        }

        void report(std::ostream &os) const {
            std::ios_base::fmtflags ff(os.flags());
            auto fp = os.precision();

            size_t grid_size = grid[0];

            os << "sparse [" << grid[0];
            for(unsigned i = 1; i < NDim; ++i) {
                os << ", " << grid[i];
                grid_size *= grid[i];
            }

            size_t bytes = phi.size() * sizeof(std::pair<index<NDim>, double>);
            size_t dense_bytes = grid_size * sizeof(double);

            double compression = static_cast<double>(bytes) / dense_bytes;
            os << "] (" << bytes << " bytes, compression: "
                << std::fixed << std::setprecision(2) << compression << ")";

            os.flags(ff);
            os.precision(fp);
        }
    private:
        point<NDim> cmin, cmax, hinv;
        index<NDim> grid;

        typedef std::map<index<NDim>, double> sparse_grid;
        sparse_grid phi;

        typedef std::array<double, 2> two_doubles;

        static std::pair<index<NDim>, double> delta_over_omega(const std::pair<index<NDim>, two_doubles> &dw) {
            return std::make_pair(dw.first, safe_divide(dw.second[0], dw.second[1]));
        }

        static void append(two_doubles &a, const two_doubles &b) {
            a[0] += b[0];
            a[1] += b[1];
        }

        double get_phi(const index<NDim> &i) const {
            typename sparse_grid::const_iterator c = phi.find(i);
            return c == phi.end() ? 0.0 : c->second;
        }
};

} // namespace detail

template <unsigned NDim>
class linear_approximation {
    public:
        template <class CooIter, class ValIter>
        linear_approximation(CooIter coo_begin, CooIter coo_end, ValIter val_begin)
        {
            size_t n = std::distance(coo_begin, coo_end);
            for(auto &v : C) v = 0.0;

            if (n <= NDim) {
                // Not enough points to get a unique plane
                C[NDim] = std::accumulate(val_begin, val_begin + n, 0.0) / n;
                return;
            }

            double A[NDim + 1][NDim + 1] = {0};

            CooIter p = coo_begin;
            ValIter v = val_begin;

            double sum_val = 0.0;

            // Solve least-squares problem to get approximation with a plane.
            for(; p != coo_end; ++p, ++v, ++n) {
                double x[NDim+1];
                for(unsigned i = 0; i < NDim; ++i) x[i] = (*p)[i];
                x[NDim] = 1.0;

                for(unsigned i = 0; i <= NDim; ++i) {
                    for(unsigned j = 0; j <= NDim; ++j) {
                        A[i][j] += x[i] * x[j];
                    }
                    C[i] += x[i] * (*v);
                }

                sum_val += (*v);
            }

            // Perform LU-factorization of A in-place
            for(unsigned k = 0; k <= NDim; ++k) {
                if (A[k][k] == 0) goto singular;

                double d = 1 / A[k][k];
                for(unsigned i = k+1; i <= NDim; ++i) {
                    A[i][k] *= d;
                    for(unsigned j = k+1; j <= NDim; ++j)
                        A[i][j] -= A[i][k] * A[k][j];
                }
                A[k][k] = d;
            }

            for(unsigned i = 0; i <= NDim; ++i)
                if (A[i][i] == 0.0) goto singular;

            // Lower triangular solve:
            for(unsigned i = 0; i <= NDim; ++i) {
                for(unsigned j = 0; j < i; ++j)
                    C[i] -= A[i][j] * C[j];
            }

            // Upper triangular solve:
            for(unsigned i = NDim+1; i --> 0; ) {
                for(unsigned j = i+1; j <= NDim; ++j)
                    C[i] -= A[i][j] * C[j];
                C[i] *= A[i][i];
            }

            return;
singular:
            for(unsigned i = 0; i < NDim; ++i) C[i] = 0.0;
            C[NDim] = sum_val / n;
        }

        double operator()(const point<NDim> &p) const {
            double f = C[NDim];

            for(unsigned i = 0; i < NDim; ++i)
                f += C[i] * p[i];

            return f;
        }
    private:
        std::array<double, NDim+1> C;
};

template <unsigned NDim>
class MBA {
    public:
        template <class CooIter, class ValIter>
        MBA(
                const point<NDim> &coo_min, const point<NDim> &coo_max, index<NDim> grid,
                CooIter coo_begin, CooIter coo_end, ValIter val_begin,
                unsigned max_levels = 8, double tol = 1e-8, double min_fill = 0.5,
                std::function<double(point<NDim>)> initial = std::function<double(point<NDim>)>()
           )
        {
            init(
                    coo_min, coo_max, grid,
                    coo_begin, coo_end, val_begin,
                    max_levels, tol, min_fill, initial
                );
        }

        template <class CooRange, class ValRange>
        MBA(
                const point<NDim> &coo_min, const point<NDim> &coo_max, index<NDim> grid,
                CooRange coo, ValRange val,
                unsigned max_levels = 8, double tol = 1e-8, double min_fill = 0.5,
                std::function<double(point<NDim>)> initial = std::function<double(point<NDim>)>()
           )
        {
            init(
                    coo_min, coo_max, grid,
                    std::begin(coo), std::end(coo), std::begin(val),
                    max_levels, tol, min_fill, initial
                );
        }

        MBA(std::ifstream &f, std::function<double(point<NDim>)> initial = std::function<double(point<NDim>)>()) {
            size_t n;
            detail::precondition(static_cast<bool>(f.read((char*)&n, sizeof(n))), "file i/o error");
            for (size_t i = 0; i < n; ++i) {
                int32_t tag;
                detail::precondition(static_cast<bool>(f.read((char*)&tag, sizeof(tag))), "file i/o error");

                switch (tag) {
                case detail::initial_tag:
                    detail::precondition(static_cast<bool>(initial), "initial function definition should be provided");
                    cl.push_back(std::make_shared<initial_approximation>(initial));
                    break;
                case detail::dense_tag:
                    cl.push_back(std::make_shared<dense_lattice>(f));
                    break;
                case detail::sparse_tag:
                    cl.push_back(std::make_shared<sparse_lattice>(f));
                    break;
                default:
                    detail::precondition(false, "unknown lattice tag in input file");
                }
            }
        }

        double operator()(const point<NDim> &p) const {
            double f = 0.0;

            for(auto &psi : cl) {
                f += (*psi)(p);
            }

            return f;
        }

        friend std::ostream& operator<<(std::ostream &os, const MBA &h) {
            size_t level = 0;
            for(auto &psi : h.cl) {
                os << "level " << ++level << ": ";
                psi->report(os);
                os << std::endl;
            }
            return os;
        }

        void write(std::ofstream &f) const {
            size_t n = cl.size();
            detail::precondition(static_cast<bool>(f.write((char*)&n, sizeof(n))), "file i/o error");
            for (auto &l : cl) {
                auto tag = l->tag();
                detail::precondition(static_cast<bool>(f.write((char*)&tag, sizeof(tag))), "file i/o error");
                l->write(f);
            }
        }

    private:
        typedef detail::control_lattice<NDim>        lattice;
        typedef detail::initial_approximation<NDim>  initial_approximation;
        typedef detail::control_lattice_dense<NDim>  dense_lattice;
        typedef detail::control_lattice_sparse<NDim> sparse_lattice;


        std::list< std::shared_ptr<lattice> > cl;

        template <class CooIter, class ValIter>
        void init(
                const point<NDim> &cmin, const point<NDim> &cmax, index<NDim> grid,
                CooIter coo_begin, CooIter coo_end, ValIter val_begin,
                unsigned max_levels, double tol, double min_fill,
                std::function<double(point<NDim>)> initial
                )
        {
            using namespace mba::detail;

            for(int i = 0; i < NDim; ++i)
                precondition(grid[i] > 1, "MBA: grid size in each dimension should be more than 1");

            const ptrdiff_t n = std::distance(coo_begin, coo_end);
            std::vector<double> val(val_begin, val_begin + n);

            double res, eps = 0.0;
            for(ptrdiff_t i = 0; i < n; ++i)
                eps = std::max(eps, std::abs(val[i]));
            eps *= tol;

            if (initial) {
                // Start with the given approximation.
                cl.push_back(std::make_shared<initial_approximation>(initial));
                res = cl.back()->residual(coo_begin, coo_end, val.begin());
                if (res <= eps) return;
            }

            size_t lev = 1;
            // Create dense head of the hierarchy.
            {
                auto psi = std::make_shared<dense_lattice>(cmin, cmax, grid, coo_begin, coo_end, val.begin());

                res = psi->residual(coo_begin, coo_end, val.begin());
                double fill = psi->fill_ratio();

                for(; (lev < max_levels) && (res > eps) && (fill > min_fill); ++lev) {
                    grid = grid * 2ul - 1ul;

                    auto f = std::make_shared<dense_lattice>(cmin, cmax, grid, coo_begin, coo_end, val.begin());

                    res = f->residual(coo_begin, coo_end, val.begin());
                    fill = f->fill_ratio();

                    f->append_refined(*psi);
                    psi.swap(f);
                }

                cl.push_back(psi);
            }

            // Create sparse tail of the hierrchy.
            for(; (lev < max_levels) && (res > eps); ++lev) {
                grid = grid * 2ul - 1ul;

                cl.push_back(std::make_shared<sparse_lattice>(
                        cmin, cmax, grid, coo_begin, coo_end, val.begin()));

                res = cl.back()->residual(coo_begin, coo_end, val.begin());
            }
        }
};

} // namespace mba

#endif
