// SPDX-License-Identifier: MIT
// Copyright (c) gpridge developers
// See LICENSE for details.
//
// Standalone benchmark driver for runtime-dlopen cuSOLVER dense symmetric
// eigendecomposition (CusolverEighLib::allEigenpairs / allEigenvalues) and
// Cholesky factorization (CusolverEighLib::choleskyLower) vs Eigen CPU.
// Fixture matches tests/gpr/linalg/CusolverEighTest.cpp (mt19937(7), K = A A^T + 1e-2 I).

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

#include "gpr/linalg/CusolverEigh.h"

namespace {

Eigen::MatrixXd makeSymFixture(int n)
{
    std::mt19937 rng(7);
    std::normal_distribution<double> nd(0.0, 1.0);
    Eigen::MatrixXd A(n, n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            A(i, j) = nd(rng);
    Eigen::MatrixXd K = A * A.transpose();
    K.diagonal().array() += 1e-2;
    return 0.5 * (K + K.transpose());
}

double elapsedSeconds(std::chrono::steady_clock::time_point t0)
{
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}

}  // namespace

int main(int argc, char** argv)
{
    std::vector<int> sizes = {512, 1024, 2048, 3072, 4096};
    if (argc > 1) {
        sizes.clear();
        for (int i = 1; i < argc; ++i) sizes.push_back(std::atoi(argv[i]));
    }
    auto& lib = gpr::linalg::CusolverEighLib::instance();
    std::cout << "available=" << (lib.available() ? 1 : 0) << "\n" << std::flush;
    if (!lib.available()) return 1;

    // Warm up CUDA context / cuSOLVER handle on a small valid matrix.
    {
        Eigen::MatrixXd w = makeSymFixture(128);
        Eigen::VectorXd we;
        Eigen::MatrixXd wv, wl;
        (void)lib.allEigenpairs(w, we, wv);
        (void)lib.choleskyLower(w, wl);
    }

    for (int n : sizes) {
        const Eigen::MatrixXd sym = makeSymFixture(n);
        Eigen::VectorXd evals_gpu, evals_novec;
        Eigen::MatrixXd evecs_gpu, L_gpu;

        auto t0 = std::chrono::steady_clock::now();
        if (!lib.allEigenpairs(sym, evals_gpu, evecs_gpu)) {
            std::cerr << "allEigenpairs failed at n=" << n << "\n";
            return 2;
        }
        const double eigh_gpu = elapsedSeconds(t0);

        t0 = std::chrono::steady_clock::now();
        if (!lib.allEigenvalues(sym, evals_novec)) {
            std::cerr << "allEigenvalues failed at n=" << n << "\n";
            return 2;
        }
        const double novec_gpu = elapsedSeconds(t0);

        t0 = std::chrono::steady_clock::now();
        Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> ref(sym);
        const double eigh_cpu = elapsedSeconds(t0);
        if (ref.info() != Eigen::Success) {
            std::cerr << "Eigen SelfAdjointEigenSolver failed at n=" << n << "\n";
            return 2;
        }
        const double eig_diff =
            (evals_gpu - ref.eigenvalues()).cwiseAbs().maxCoeff() /
            std::max(1.0, ref.eigenvalues().cwiseAbs().maxCoeff());

        t0 = std::chrono::steady_clock::now();
        if (!lib.choleskyLower(sym, L_gpu)) {
            std::cerr << "choleskyLower failed at n=" << n << "\n";
            return 2;
        }
        const double chol_gpu = elapsedSeconds(t0);

        t0 = std::chrono::steady_clock::now();
        Eigen::LLT<Eigen::MatrixXd> llt_ref(sym);
        const double chol_cpu = elapsedSeconds(t0);
        if (llt_ref.info() != Eigen::Success) {
            std::cerr << "Eigen LLT failed at n=" << n << "\n";
            return 2;
        }
        const Eigen::MatrixXd L_ref = llt_ref.matrixL();
        const double chol_diff =
            (L_gpu - L_ref).norm() / std::max(1.0, L_ref.norm());

        const double scratch_mib =
            static_cast<double>(lib.peakScratchBytes()) / (1024.0 * 1024.0);

        std::cout << "n=" << n
                  << std::fixed << std::setprecision(4)
                  << " eigh_gpu=" << eigh_gpu
                  << " novec_gpu=" << novec_gpu
                  << " eigh_cpu=" << eigh_cpu
                  << " chol_gpu=" << chol_gpu
                  << " chol_cpu=" << chol_cpu
                  << std::scientific << std::setprecision(3)
                  << " eig_diff=" << eig_diff
                  << " chol_diff=" << chol_diff
                  << std::fixed << std::setprecision(1)
                  << " scratch_mib=" << scratch_mib << "\n"
                  << std::flush;
    }
    return 0;
}
