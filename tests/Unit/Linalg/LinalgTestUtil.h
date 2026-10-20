/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   LinalgTestUtil.h
 *  模块:   tests/Unit/Linalg（L3 稠密线性代数）
 *  职责:   L3 测试的共享工具：确定性伪随机源、范数、矩阵乘与行置换
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **确定性伪随机源**：随机化路径与"1000 组随机矩阵"的断言（07 篇 §6 锚点
 *      13/18）必须可复现 ⇒ 不用 <random> 的实现相关引擎，改用显式 xorshift64
 *      （位级可复现，03 篇 §6）。
 *
 *      **测试侧独立实现**：范数、矩阵乘、行置换在测试侧另写一份 ⇒ 被测实现与
 *      参考实现互为对照；"自己算自己"的同源错误查不出来。
 *
 *      **栈上缓冲按规模定容**：本层的断言规模最大 n = 64（另有一例 n = 1024
 *      只做超范围拒绝，不需要缓冲）⇒ 用定长数组而非动态容器，保持测试可读。
 *------------------------------------------------------------------------------
 *  依赖:   XMath/Linalg/Matrix.h
 *  导出:   lt 命名空间下的伪随机源、范数与矩阵工具
 *  不变量: NextU64 的输出只依赖状态；Mul 的归约顺序按下标递增固定
 *  线程:   单线程（测试工具）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_TESTS_UNIT_LINALG_LINALGTESTUTIL_H
#define XMATH_TESTS_UNIT_LINALG_LINALGTESTUTIL_H

#include <cmath>
#include <cstdint>

#include "XMath/Linalg/Matrix.h"

namespace lt {

/// 测试用最大矩阵规模（栈上缓冲按此定容）
const int64_t kMaxDim = 64;

/// 哨兵值：用于"失败不写出参"的观察（取一个不可能自然出现的有限值）
const double kSentinel = -1.2345678901234e+100;

/// xorshift64：确定性伪随机源（位级可复现，03 篇 §6）
inline uint64_t NextU64(uint64_t& state)
{
    state ^= state << 13;
    state ^= state >> 7;
    state ^= state << 17;
    return state;
}

/// [lo, hi) 区间的均匀随机 double
inline double NextUniform(uint64_t& state, double lo, double hi)
{
    const uint64_t r = NextU64(state);
    const double u = static_cast<double>(r >> 11) / 9007199254740992.0; /* 2^53 */
    return lo + (u * (hi - lo));
}

/// 填充行主序缓冲（元素下标递增，顺序固定 ⇒ 可复现）
inline void FillRandom(double* a, int64_t count, uint64_t& state, double lo, double hi)
{
    for (int64_t i = 0; i < count; ++i) {
        a[i] = NextUniform(state, lo, hi);
    }
}

/// 无穷范数（逐行绝对值之和的最大者；串行累加）
inline double NormInf(const double* a, int64_t rows, int64_t cols)
{
    double best = 0.0;
    for (int64_t r = 0; r < rows; ++r) {
        double sum = 0.0;
        for (int64_t c = 0; c < cols; ++c) {
            sum += std::fabs(a[(r * cols) + c]);
        }
        if (sum > best) {
            best = sum;
        }
    }
    return best;
}

/// 1-范数（逐列绝对值之和的最大者；串行累加）
inline double NormOne(const double* a, int64_t rows, int64_t cols)
{
    double best = 0.0;
    for (int64_t c = 0; c < cols; ++c) {
        double sum = 0.0;
        for (int64_t r = 0; r < rows; ++r) {
            sum += std::fabs(a[(r * cols) + c]);
        }
        if (sum > best) {
            best = sum;
        }
    }
    return best;
}

/// Frobenius 范数（串行累加）
inline double NormFrob(const double* a, int64_t rows, int64_t cols)
{
    double sum = 0.0;
    for (int64_t i = 0; i < rows * cols; ++i) {
        sum += a[i] * a[i];
    }
    return std::sqrt(sum);
}

/// C = A·B（A 为 m×k，B 为 k×n；内积按下标递增串行累加）
inline void Mul(const double* a, int64_t m, int64_t k, const double* b, int64_t n, double* c)
{
    for (int64_t i = 0; i < m; ++i) {
        for (int64_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int64_t t = 0; t < k; ++t) {
                sum += a[(i * k) + t] * b[(t * n) + j];
            }
            c[(i * n) + j] = sum;
        }
    }
}

/// 按主元序列对矩阵的行依次施加交换（得到 P·A）
/// @note 交换顺序与分解时一致（第 s 步交换第 s 行与第 piv[s] 行）
inline void ApplyRowSwaps(double* a, int64_t rows, int64_t cols, const int64_t* piv, int64_t count)
{
    for (int64_t s = 0; s < count; ++s) {
        const int64_t p = piv[s];
        if ((p < 0) || (p >= rows) || (p == s)) {
            continue;
        }
        for (int64_t c = 0; c < cols; ++c) {
            const double t = a[(s * cols) + c];
            a[(s * cols) + c] = a[(p * cols) + c];
            a[(p * cols) + c] = t;
        }
    }
}

/// 按列主元序列对矩阵的列依次施加交换（得到 A·P）
inline void ApplyColSwaps(double* a, int64_t rows, int64_t cols, const int64_t* piv, int64_t count)
{
    for (int64_t s = 0; s < count; ++s) {
        const int64_t p = piv[s];
        if ((p < 0) || (p >= cols) || (p == s)) {
            continue;
        }
        for (int64_t r = 0; r < rows; ++r) {
            const double t = a[(r * cols) + s];
            a[(r * cols) + s] = a[(r * cols) + p];
            a[(r * cols) + p] = t;
        }
    }
}

/// 视图元素读取
inline double At(const XmMatrixView& v, int64_t r, int64_t c)
{
    return v.data[(r * v.rowStride) + (c * v.colStride)];
}

/// 两视图的逐元素最大偏差
inline double MaxDiff(const XmMatrixView& a, const XmMatrixView& b)
{
    double worst = 0.0;
    for (int64_t r = 0; r < a.rows; ++r) {
        for (int64_t c = 0; c < a.cols; ++c) {
            const double d = std::fabs(At(a, r, c) - At(b, r, c));
            if (d > worst) {
                worst = d;
            }
        }
    }
    return worst;
}

} /* namespace lt */

#endif /* XMATH_TESTS_UNIT_LINALG_LINALGTESTUTIL_H */
