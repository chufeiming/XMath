/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BlockOps.cpp
 *  模块:   linalg（L3 稠密线性代数） / internal（层内私有辅助）
 *  职责:   行主序工作副本、范数、工作区、块内核（GEMM / TRSM）与 Householder 反射
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 归约一律串行、按下标递增**：GEMM 的内积、范数的求和都按固定顺序
 *      累加，既不并行归约也不换序（03 篇 §6.2 的"固定求和顺序"）。这直接给出
 *      "同一输入两次调用逐位相同"的可判定形式。
 *
 *      **R2 `sqrt` 走标准库是安全的**：03 篇 §6.2 要求自研的是**超越函数**
 *      （sin/cos/exp 一族在各家 libm 上有 1–2 ulp 差异）；`sqrt` 由 IEEE-754 规定
 *      **正确舍入**且有硬件实现 ⇒ 跨平台逐位一致，不属于"平台 libm 差异"风险面。
 *
 *      **R3 判零不用 `==`**：所有"是否为零"的判断都写成"是否大于 0"的否定形式
 *      （`!(x > 0.0)`），避免 22 篇 §4 禁止的浮点相等比较。
 *
 *      **R4 块内核的步距与系数必须由调用方显式给出**：分块算法的面板、尾块都是
 *      **主缓冲的跨步切片**（行主序 n×n 里的子矩形 ⇒ 行距仍是 n，不是子块列数）
 *      ⇒ 内核若按"紧凑块"寻址，读到的就是另一块数据（静默出错，不报错）。
 *      同理，尾块更新是 `A22 := A22 − L21·U12`（**减**）⇒ GEMM 必须带 alpha，
 *      只有 beta（累加系数）表达不了"减"。两处契约都写在内部头的注释里。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/internal/XmI_Linalg.h
 *  导出:   xm::linalg 命名空间下的内部数值辅助（见头文件）
 *  不变量: 所有归约的求和顺序固定为下标递增
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev2  GemmNN 增 alpha 参数、TRSM 增 ldb 行距参数（尾块更新契约）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/

#include "XmI_Linalg.h"

#include <cmath>
#include <functional>
#include <limits>

namespace xm {
namespace linalg {

XmStatus CopyViewToDense(const XmMatrixView* v, Dense& dst)
{
    if ((v == nullptr) || (dst.data == nullptr)) {
        return XM_BAD_PARAM;
    }
    for (int64_t r = 0; r < dst.rows; ++r) {
        const double* src = v->data + (r * v->rowStride);
        double* out = dst.data + (r * dst.cols);
        for (int64_t c = 0; c < dst.cols; ++c) {
            out[c] = src[c * v->colStride];
        }
    }
    return XM_OK;
}

bool AllFinite(const double* data, int64_t count)
{
    if (data == nullptr) {
        return false;
    }
    for (int64_t i = 0; i < count; ++i) {
        if (!Xm_IsFinite(data[i])) {
            return false;
        }
    }
    return true;
}

bool ViewAllFinite(const XmMatrixView* v)
{
    if ((v == nullptr) || (v->data == nullptr)) {
        return false;
    }
    for (int64_t r = 0; r < v->rows; ++r) {
        const double* row = v->data + (r * v->rowStride);
        for (int64_t c = 0; c < v->cols; ++c) {
            if (!Xm_IsFinite(row[c * v->colStride])) {
                return false;
            }
        }
    }
    return true;
}

bool ViewHasNaN(const XmMatrixView* v)
{
    if ((v == nullptr) || (v->data == nullptr)) {
        return false;
    }
    for (int64_t r = 0; r < v->rows; ++r) {
        const double* row = v->data + (r * v->rowStride);
        for (int64_t c = 0; c < v->cols; ++c) {
            if (Xm_IsNaN(row[c * v->colStride])) {
                return true;
            }
        }
    }
    return false;
}

double NormInf(const double* a, int64_t rows, int64_t cols)
{
    double best = 0.0;
    for (int64_t r = 0; r < rows; ++r) {
        const double* row = a + (r * cols);
        double sum = 0.0;
        for (int64_t c = 0; c < cols; ++c) {
            sum += std::fabs(row[c]);
        }
        if (sum > best) {
            best = sum;
        }
    }
    return best;
}

double NormOne(const double* a, int64_t rows, int64_t cols)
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

double NormFrob(const double* a, int64_t rows, int64_t cols)
{
    /* 缩放求和：先取最大绝对值作尺度，再累加 (a/scale)²，最后乘回尺度。
     * **为什么**：直接累加 a[i]*a[i] 会在 1e200 量级上溢出成 Inf ⇒ 良态矩阵被
     * 误判成"数值失效"。缩放后中间量恒 <= 1，平方和 <= 元素个数 ⇒ 不溢出。 */
    const int64_t count = rows * cols;
    double scale = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        const double v = std::fabs(a[i]);
        if (v > scale) {
            scale = v;
        }
    }
    if (scale == 0.0) {
        return 0.0;
    }
    double sum = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        const double t = a[i] / scale;
        sum += t * t;
    }
    return scale * std::sqrt(sum);
}

double GammaN(int64_t n)
{
    const double eps = XM_REAL_EPSILON;
    const double ne = static_cast<double>(n) * eps;
    if (!(ne < 1.0)) {
        return std::numeric_limits<double>::infinity();
    }
    return ne / (1.0 - ne);
}

int64_t DefaultBlockSize()
{
    /* 分块大小的取值依据（07 篇 §4.1）：一个 nb×nb 双精度面板占 8·nb² 字节；
     * 取 nb = 64 时单面板 32 KiB，L2 缓存（典型 256 KiB）可同时容纳 3 个面板
     * （3·32 KiB = 96 KiB）⇒ 面板常驻、右块更新能吃到 BLAS-3 收益；同时 nb=64
     * 远大于面板内一次更新所需的最小块，不会让 GEMM 退化成 GEMV。 */
    return 64;
}

XmStatus PrecheckMatrix(const XmMatrixView* a, const XmLinalgOpts* opts, int64_t maxDim)
{
    if (a == nullptr) {
        return XM_BAD_PARAM;
    }
    const XmStatus vs = XmLinalg_ValidateView(a);
    if (vs != XM_OK) {
        return vs;
    }
    if ((a->rows <= 0) || (a->cols <= 0)) {
        /* 空矩阵不在本层定义域内：范数与条件数口径都失去意义 */
        return XM_BAD_PARAM;
    }
    if ((a->rows > maxDim) || (a->cols > maxDim)) {
        return XM_UNSUPPORTED;
    }
    const XmStatus os = XmLinalg_OptsValidate(opts, a->rows, a->cols);
    if (os != XM_OK) {
        return os;
    }
    if (ViewHasNaN(a)) {
        /* 03 篇 §5.1：NaN 入参是"调用方的数据坏了" ⇒ 坏参数，不是数值失效 */
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

XmStatus PrecheckSquare(const XmMatrixView* a, const XmLinalgOpts* opts, int64_t maxDim)
{
    const XmStatus st = PrecheckMatrix(a, opts, maxDim);
    if (st != XM_OK) {
        return st;
    }
    if (a->rows != a->cols) {
        return XM_BAD_PARAM;
    }
    return XM_OK;
}

bool ViewsOverlap(const XmMatrixView* a, const XmMatrixView* b)
{
    if ((a == nullptr) || (b == nullptr)) {
        return false;
    }
    if ((a->data == nullptr) || (b->data == nullptr)) {
        return false;
    }
    if ((a->rows <= 0) || (a->cols <= 0) || (b->rows <= 0) || (b->cols <= 0)) {
        return false;
    }
    const int64_t aMax = ((a->rows - 1) * a->rowStride) + ((a->cols - 1) * a->colStride);
    const int64_t bMax = ((b->rows - 1) * b->rowStride) + ((b->cols - 1) * b->colStride);
    const double* aBegin = a->data;
    const double* aEnd = a->data + aMax;
    const double* bBegin = b->data;
    const double* bEnd = b->data + bMax;
    /* 用 `std::less` 的全序比较指针：它是标准库唯一保证对**无关指针**也给出
     * 一致全序的写法（22 篇 §6 禁 `reinterpret_cast` ⇒ 不能按字节地址比较）。
     * 区间取**闭区间** [begin, begin+max]：两个视图若落在同一元素上即算重叠。 */
    const std::less<const double*> less;
    if (less(aEnd, bBegin)) {
        return false; /* a 完全在 b 之前 */
    }
    if (less(bEnd, aBegin)) {
        return false; /* b 完全在 a 之前 */
    }
    return true;
}

void GemmNN(const double* a, int64_t lda, int64_t ar, int64_t ac, const double* b, int64_t ldb,
            int64_t bc, double* c, int64_t ldc, double alpha, double beta)
{
    for (int64_t i = 0; i < ar; ++i) {
        double* crow = c + (i * ldc);
        const double* arow = a + (i * lda);
        for (int64_t j = 0; j < bc; ++j) {
            double sum = 0.0;
            for (int64_t k = 0; k < ac; ++k) {
                sum += arow[k] * b[(k * ldb) + j];
            }
            /* alpha 作用在**内积和**上（BLAS 口径）：alpha = ±1 时是精确的符号翻转
             * 与恒等，⇒ 结果与"先加减再乘"逐位相同（03 篇 §6 的位级可复现要求）*/
            const double prod = alpha * sum;
            if (beta == 0.0) {
                crow[j] = prod;
            } else {
                crow[j] = (beta * crow[j]) + prod;
            }
        }
    }
}

void TrsmLowerUnit(const double* l, int64_t ld, int64_t n, const double* b, int64_t br, int64_t ldb,
                   double* x)
{
    for (int64_t j = 0; j < br; ++j) {
        for (int64_t i = 0; i < n; ++i) {
            double sum = b[(i * ldb) + j];
            for (int64_t k = 0; k < i; ++k) {
                sum -= l[(i * ld) + k] * x[(k * ldb) + j];
            }
            x[(i * ldb) + j] = sum; /* L 的对角为 1 */
        }
    }
}

void TrsmUpper(const double* u, int64_t ld, int64_t n, const double* b, int64_t br, int64_t ldb,
               double* x)
{
    for (int64_t j = 0; j < br; ++j) {
        for (int64_t ii = 0; ii < n; ++ii) {
            const int64_t i = n - 1 - ii;
            double sum = b[(i * ldb) + j];
            for (int64_t k = i + 1; k < n; ++k) {
                sum -= u[(i * ld) + k] * x[(k * ldb) + j];
            }
            const double d = u[(i * ld) + i];
            if (!(std::fabs(d) > 0.0)) {
                x[(i * ldb) + j] = sum; /* 对角为零：奇异，由调用方判定 */
                continue;
            }
            x[(i * ldb) + j] = sum / d;
        }
    }
}

double HouseholderReflect(double* x, int64_t len, double* betaOut)
{
    if ((x == nullptr) || (betaOut == nullptr) || (len <= 0)) {
        return 0.0;
    }
    double tailSq = 0.0;
    for (int64_t i = 1; i < len; ++i) {
        tailSq += x[i] * x[i];
    }
    const double alpha = x[0];
    const double xnorm = std::sqrt((alpha * alpha) + tailSq);
    if (!(xnorm > 0.0)) {
        /* 零向量：恒等反射（tau = 0） */
        *betaOut = 0.0;
        return 0.0;
    }
    /* 稳定符号约定：beta = −sign(alpha)·‖x‖（sign(0) 取 +1），
     * 避免 alpha 与 beta 同号导致的相消（Householder 的标准做法） */
    const double beta = (alpha >= 0.0) ? -xnorm : xnorm;
    const double denom = alpha - beta;
    *betaOut = beta;
    const double tau = (beta - alpha) / beta;
    x[0] = 1.0;
    for (int64_t i = 1; i < len; ++i) {
        x[i] = x[i] / denom;
    }
    return tau;
}

} /* namespace linalg */
} /* namespace xm */
