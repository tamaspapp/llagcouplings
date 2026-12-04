// Optimal-transport coupling of two Gibbs categorical draws

#pragma once
#include <Eigen/Dense>
#include <cassert>
#include "partition.hpp"

using MatrixXdRowMajor = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
using MatrixXiRowMajor = Eigen::Matrix<int, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

// IntersectionMatrix(kx, ky) = number of points assigned to cluster kx in X
// and cluster ky in Y
struct IntersectionMatrix {
    MatrixXiRowMajor mat;
    int KX = 0, KY = 0;

    int& operator()(int kx, int ky) {
        assert(kx >= 0 && kx < KX && ky >= 0 && ky < KY);
        return mat(kx, ky);
    }
    int operator()(int kx, int ky) const {
        assert(kx >= 0 && kx < KX && ky >= 0 && ky < KY);
        return mat(kx, ky);
    }

    void delete_row(int c) {
        if (c < KX - 1) mat.block(c, 0, KX - 1 - c, KY) = mat.block(c + 1, 0, KX - 1 - c, KY);
        KX--;
        mat.conservativeResize(KX, KY);
    }
    void delete_col(int c) {
        if (c < KY - 1) mat.block(0, c, KX, KY - 1 - c) = mat.block(0, c + 1, KX, KY - 1 - c);
        KY--;
        mat.conservativeResize(KX, KY);
    }
    void append_row() { KX++; mat.conservativeResize(KX, KY); mat.row(KX - 1).setZero(); }
    void append_col() { KY++; mat.conservativeResize(KX, KY); mat.col(KY - 1).setZero(); }
};

// Built once per coupled_kernel call from the two chains' current label, at negligible O(N) cost
inline IntersectionMatrix build_intersection_matrix(const Partition& X, const Partition& Y) {
    IntersectionMatrix imat;
    imat.KX = X.nClusts(); imat.KY = Y.nClusts();
    imat.mat = MatrixXiRowMajor::Zero(imat.KX, imat.KY);
    for (size_t n = 0; n < X.z.size(); ++n) imat(X.z[n], Y.z[n])++;
    return imat;
}

// cost(kx, ky) is (twice) the number of pairs split by assigning the point
// to (kx, ky) instead of keeping X and Y's partitions maximally aligned;
// the last row/column price assigning to a brand-new cluster in one chain.
inline void build_cost_matrix(const Partition& X, const Partition& Y,
                               const IntersectionMatrix& imat, MatrixXdRowMajor& cost) {
    int KX = X.nClusts(), KY = Y.nClusts();
    cost.conservativeResize(KX + 1, KY + 1);
    for (int kx = 0; kx < KX; ++kx) {
        double sx = (double)X.sizes[kx];
        for (int ky = 0; ky < KY; ++ky) {
            double sy = (double)Y.sizes[ky];
            cost(kx, ky) = 2.0 * (sx + sy - 2.0 * imat(kx, ky));
        }
        cost(kx, KY) = 2.0 * sx;
    }
    for (int ky = 0; ky < KY; ++ky) cost(KX, ky) = 2.0 * (double)Y.sizes[ky];
    cost(KX, KY) = 0.0;
}

// Draw (newx, newy) from the discrete coupling matrix G via inversion.
inline std::pair<int, int> sample_from_coupling(const MatrixXdRowMajor& G, double u) {
    double cum = 0.0;
    int cols = G.cols();
    for (int i = 0; i < G.size(); ++i) {
        cum += G.data()[i];
        if (u < cum) return {i / cols, i % cols};
    }
    for (int i = G.size() - 1; i >= 0; --i) if (G.data()[i] > 0) return {i / cols, i % cols};
    return {0, 0};
}

// Number of point pairs assigned together in exactly one of X, Y; zero iff
// X and Y are the same partition (coalescence -- cluster labels themselves
// may still differ, only the partition structure has to match).
inline int partition_distance(const Partition& X, const Partition& Y, const IntersectionMatrix& imat) {
    int d = 0;
    for (int sx : X.sizes) d += sx * sx;
    for (int sy : Y.sizes) d += sy * sy;
    return d - 2 * imat.mat.array().square().sum();
}
