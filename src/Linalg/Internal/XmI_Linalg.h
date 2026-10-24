/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   XmI_Linalg.h
 *  模块:   linalg（L3 稠密线性代数） / internal（层内私有辅助）
 *  职责:   层内共享的行主序工作副本、工作区分配器、范数与块内核辅助、秩判定规则、
 *          实对称 / 非对称特征值的层内私有入口（迭代预算可注入）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 私有头不进公共 ABI**：按 01 篇 §7.2，层内私有头带 `XmI` 前缀并置于
 *      `src/Linalg/Internal/`，公共头永不包含它。
 *
 *      **R2 归约顺序固定是位级可复现的落点**：本文件里的所有归约（点积、范数、
 *      GEMM 的内积）一律**串行、按下标递增**累加，既不并行归约也不改变顺序
 *      （03 篇 §6.2）。这是"同一输入两次调用逐位相同"的可判定形式。
 *
 *      **R3 工作区只有两个来源**：调用方缓冲（两段式契约：调用方拥有）或内部
 *      `XmMem` 分配（调用方不想管容量时）。两条路径都不走裸 `new/delete`
 *      （22 篇 §5）。
 *
 *      **R4 未收敛路径必须能被确定性触发**：D-71 裁定「QL 迭代未完全收敛 ⇒ 入口返回
 *      `XM_CONVERGENCE` 且不写出参」（03 篇 §5.1.1：迭代类 API 在预算耗尽时必须
 *      返回 `XM_CONVERGENCE`，否则调用方无从察觉它其实没收敛）⇒ 该分支必须
 *      **可测**；但"迭代预算"属公共面语义，公共面**不新增**可配置项 ⇒ 改为层内私有
 *      入口 `SymEigenImpl`（预算作形参）⇒ 白盒测试用本入口注入极小预算，确定性触发
 *      该路径；公共入口 `XmLinalg_SymEigen` = 本入口 + 层内默认预算。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision、core/mem、linalg/matrix、linalg/opts、
 *          linalg/rank
 *  导出:   xm::linalg 命名空间下的 Workspace、Dense 与数值辅助（含 ScaledNorm2 /
 *          ScaledHypot）、DecideRank、SymEigenImpl（实对称特征值的层内私有入口）、
 *          NonsymEigenImpl（非对称特征值的层内私有入口）
 *  不变量: Dense 的 data 恒为行主序连续缓冲；Workspace 的 Alloc 恒返回不重叠的块
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev4  增补非对称特征值的层内私有入口 NonsymEigenImpl（预算可注入
 *                      + 可选输出 Schur 形式 T 与变换 Q ⇒ 白盒验证相似性残差）；
 *                      并把缩放范数助手 ScaledNorm2 / ScaledHypot **上提**到本共享头
 *                      （02 篇 §4.1 单一实现点：两条特征值路径需同一口径 ⇒ 不可各写
 *                      一份；实对称路径的实现文件改为调用本处）
 *      2026-10-23  rev3  增补实对称特征值的层内私有入口 SymEigenImpl（迭代预算可注入）：
 *                      D-71 裁定要求「未收敛 ⇒ XM_CONVERGENCE 且不写出参」可被确定性
 *                      触发 ⇒ 预算做成层内私有形参，公共面不动（ABI 零漂移）
 *      2026-10-21  rev2  块内核契约补全：GemmNN 增 alpha（尾块更新要"减"不能只"加"）、
 *                      TRSM 增 ldb（B/X 是主缓冲的跨步切片，行距不是列数）
 *      2026-10-20  rev1  初版（L3-T1：稠密线性代数层）
 *============================================================================*/
#ifndef XMATH_LINALG_INTERNAL_XMI_LINALG_H
#define XMATH_LINALG_INTERNAL_XMI_LINALG_H

#include <stdint.h>

#include <cmath>

#include "XMath/Core/Mem.h"
#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"
#include "XMath/Linalg/Eigen.h"
#include "XMath/Linalg/Matrix.h"
#include "XMath/Linalg/Opts.h"
#include "XMath/Linalg/Rank.h"

namespace xm {
namespace linalg {

/// 行主序稠密工作副本（层内私有；不复制语义外的任何东西）
struct Dense {
    double* data = nullptr;  ///< 行主序连续缓冲
    int64_t rows = 0;        ///< 行数
    int64_t cols = 0;        ///< 列数

    /// 取元素引用（行主序索引）
    double& operator()(int64_t r, int64_t c) const
    {
        return data[(r * cols) + c];
    }
};

/// 工作区：bump 分配器（调用方缓冲优先，其次内部 XmMem 分配）
/// @note **按字节记账**而非按 double 个数：主元索引需要 int64_t 数组，若用 double
///       数组承载就得靠 `reinterpret_cast` 改指针类型（22 篇 §6 禁）⇒ 本类改为
///       字节游标，分配时用 `static_cast` 从 `void*` 落地类型。
/// @note 对齐：基址由 `XmMem_Alloc` 保证 ≥ 8 字节对齐；所有游标增量都是 8 的倍数
///       ⇒ 切出的 `double` 与 `int64_t` 块均保持 8 字节对齐。
class Workspace {
public:
    Workspace() = default;

    /// 析构：内部分配的缓冲在此释放（走 XmMem）
    ~Workspace()
    {
        if (m_owned && (m_base != nullptr)) {
            XmMem_Free(m_base);
        }
        m_base = nullptr;
    }

    Workspace(const Workspace&) = delete;
    Workspace& operator=(const Workspace&) = delete;

    /// 初始化：caller 非空时借用之，否则内部分配 words 个 double
    XmStatus Init(void* caller, int64_t words)
    {
        m_base = nullptr;
        m_capacityBytes = 0;
        m_usedBytes = 0;
        m_owned = false;
        if (words < 0) {
            return XM_BAD_PARAM;
        }
        if (caller != nullptr) {
            m_base = caller;
            m_capacityBytes = words * static_cast<int64_t>(sizeof(double));
            return XM_OK;
        }
        if (words == 0) {
            return XM_OK;
        }
        void* raw = nullptr;
        const XmStatus st = XmMem_Alloc(static_cast<size_t>(words) * sizeof(double), &raw);
        if (st != XM_OK) {
            return st;
        }
        m_base = raw;
        m_capacityBytes = words * static_cast<int64_t>(sizeof(double));
        m_owned = true;
        return XM_OK;
    }

    /// 划一块 words 个 double 的工作区；容量不足返回 nullptr
    double* Alloc(int64_t words)
    {
        if (words < 0) {
            return nullptr;
        }
        return static_cast<double*>(AllocBytes(words * static_cast<int64_t>(sizeof(double))));
    }

    /// 划一块 count 个 int64_t 的工作区；容量不足返回 nullptr
    /// @note 与 double 区共用同一块缓冲；字节游标保证 8 字节对齐（见类注释）
    int64_t* AllocInts(int64_t count)
    {
        if (count < 0) {
            return nullptr;
        }
        return static_cast<int64_t*>(AllocBytes(count * static_cast<int64_t>(sizeof(int64_t))));
    }

    /// 已用容量（double 个数）
    int64_t Used() const { return m_usedBytes / static_cast<int64_t>(sizeof(double)); }

    /// 总容量（double 个数）
    int64_t Capacity() const { return m_capacityBytes / static_cast<int64_t>(sizeof(double)); }

private:
    /// 从字节游标切出一段；容量不足返回 nullptr
    void* AllocBytes(int64_t bytes)
    {
        if ((bytes < 0) || (m_base == nullptr)) {
            return nullptr;
        }
        if (m_usedBytes + bytes > m_capacityBytes) {
            return nullptr;
        }
        void* p = static_cast<char*>(m_base) + m_usedBytes;
        m_usedBytes += bytes;
        return p;
    }

    void* m_base = nullptr;
    int64_t m_capacityBytes = 0;
    int64_t m_usedBytes = 0;
    bool m_owned = false;
};

/// 视图 → 行主序稠密副本（按行优先、列序递增的固定顺序拷贝）
XmStatus CopyViewToDense(const XmMatrixView* v, Dense& dst);

/// 入参是否全为有限值（NaN 与 ±Inf 都判否；本层把 ±Inf 也当坏输入保守处理）
bool AllFinite(const double* data, int64_t count);

/// 视图内容是否全为有限值
bool ViewAllFinite(const XmMatrixView* v);

/// 视图内容是否含 NaN（NaN 入参判坏参数，03 篇 §5.1）
bool ViewHasNaN(const XmMatrixView* v);

/// 矩阵的无穷范数（逐行绝对值之和的最大者；串行累加）
double NormInf(const double* a, int64_t rows, int64_t cols);

/// 矩阵的 1-范数（逐列绝对值之和的最大者；串行累加）
double NormOne(const double* a, int64_t rows, int64_t cols);

/// 矩阵的 Frobenius 范数（串行累加）
double NormFrob(const double* a, int64_t rows, int64_t cols);

/// γ_n = n·eps/(1 − n·eps)（高斯数增长因子；n·eps >= 1 时取 +inf）
double GammaN(int64_t n);

/// 默认分块大小：取 64（L2 缓存启发式，见头文件说明）
int64_t DefaultBlockSize();

/// 公共前置校验：视图合法、选项合规、规模在内置覆盖内
XmStatus PrecheckMatrix(const XmMatrixView* a, const XmLinalgOpts* opts, int64_t maxDim);

/// 公共前置校验：方阵视图合法、选项合规、规模在内置覆盖内
XmStatus PrecheckSquare(const XmMatrixView* a, const XmLinalgOpts* opts, int64_t maxDim);

/// 两个视图的存储区间是否重叠（写入型入口据此拒绝输入输出别名，07 篇 §2.1）
bool ViewsOverlap(const XmMatrixView* a, const XmMatrixView* b);

/// 有界判零：|x| 是否恰为 0（不用浮点 ==；NaN 判为非零）
inline bool IsZero(double x)
{
    return (x <= 0.0) && (x >= 0.0);
}

/// 缩放求 2-范数：‖x‖₂ = scale·√(Σ(x_i/scale)²)
/// @param[in] x      首元素地址
/// @param[in] count  元素个数
/// @param[in] stride 相邻元素的间隔（元素个数；1 = 连续）
/// @note **为什么要缩放**（03 篇 §5.1 的「可缩放则缩放」裁定）：直接累加 x_i² 在
///       |x_i| ≳ 1e154 时会溢出成 Inf ⇒ 良态矩阵被误判成「数值失效」。
/// @note 归约顺序固定为下标递增（03 篇 §6.2）⇒ 位级可复现。
/// @note **放在层内共享头**而不是各实现各写一份（02 篇 §4.1 的单一实现点纪律）：
///       实对称路径（`Factor/Eigen.cpp`）与非对称路径（`Factor/NonsymEigen.cpp`）
///       需要**同一口径**的缩放范数 ⇒ 两份实现会漂移。
inline double ScaledNorm2(const double* x, int64_t count, int64_t stride)
{
    double scale = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        const double v = std::fabs(x[i * stride]);
        if (v > scale) {
            scale = v;
        }
    }
    if (IsZero(scale)) {
        return 0.0;
    }
    double sum = 0.0;
    for (int64_t i = 0; i < count; ++i) {
        const double t = x[i * stride] / scale;
        sum += t * t;
    }
    return scale * std::sqrt(sum);
}

/// 缩放求 √(a² + b²)（口径同 ScaledNorm2：避免 a²+b² 中间量溢出）
inline double ScaledHypot(double a, double b)
{
    const double aa = std::fabs(a);
    const double ab = std::fabs(b);
    const double scale = (aa > ab) ? aa : ab;
    if (IsZero(scale)) {
        return 0.0;
    }
    const double ta = a / scale;
    const double tb = b / scale;
    return scale * std::sqrt((ta * ta) + (tb * tb));
}

/// C = alpha·A·B + beta·C（行主序；内积按下标递增串行累加；beta=0 表示覆写）
/// @param[in]  a    左矩阵（ar×ac，行距 lda）
/// @param[in]  lda  a 的行距（元素个数）
/// @param[in]  ar   a 的行数
/// @param[in]  ac   a 的列数
/// @param[in]  b    右矩阵（ac×bc，行距 ldb）
/// @param[in]  ldb  b 的行距
/// @param[in]  bc   b 的列数
/// @param[out] c    结果矩阵（ar×bc，行距 ldc）
/// @param[in]  ldc  c 的行距
/// @param[in]  alpha A·B 的标量系数（尾块更新取 −1 ⇒ C := C − A·B）
/// @param[in]  beta  C 的标量系数（0 = 覆写；1 = 累加）
void GemmNN(const double* a, int64_t lda, int64_t ar, int64_t ac, const double* b, int64_t ldb,
            int64_t bc, double* c, int64_t ldc, double alpha, double beta);

/// X = L⁻¹·B（L 为下三角、单位对角，行主序 n×n，行距 ld；B 为 n×br，**行距 ldb**）
/// @note X 与 B **同布局同行距**（就地更新时二者是同一块缓冲）
void TrsmLowerUnit(const double* l, int64_t ld, int64_t n, const double* b, int64_t br, int64_t ldb,
                   double* x);

/// X = U⁻¹·B（U 为上三角，行主序 n×n，行距 ld；B 为 n×br，**行距 ldb**）
/// @note X 与 B **同布局同行距**（就地更新时二者是同一块缓冲）
void TrsmUpper(const double* u, int64_t ld, int64_t n, const double* b, int64_t br, int64_t ldb,
               double* x);

/// 生成 Householder 反射（x 的长度 len；x 被改写为反射向量 v，v[0] = 1）
/// @param[in,out] x     反射向量输入与输出
/// @param[in]     len   向量长度
/// @param[out]    beta  反射后首元素的取值（写入 x[0] 之前的 beta）
/// @return tau（0 表示恒等反射）
/// @note 稳定的符号约定：beta = −sign(x0)·‖x‖
double HouseholderReflect(double* x, int64_t len, double* betaOut);

/// 后向误差界归算：γ_n·scale（E1 舍入来源；scale 由分解结果直接算出 ⇒ 是**上界**）
double BackwardBound(int64_t n, double scale);

/// 填入"误差界未知"的出参（abs = +inf；03 篇 §3.3 的诚实出口）
void FillUnknownBound(XmErrBound* err);

/// 填入纯绝对误差界（rel = 0 ⇒ 在 L0 的加法语义下不给出更严的承诺）
void FillAbsBound(XmErrBound* err, double absBound);

/// 后向误差的可判定性：有效误差界 ⇒ XM_CERT_BOUNDED
XmCert CertForBackwardError();

/// 秩判定（07 篇 §4.6）：由**降序**奇异值序列给出阈值 τ、不可判带 δ、判定秩与
/// 两个候选秩
/// @param[in]  sigma  降序奇异值序列（长度 = count）
/// @param[in]  count  奇异值个数（= min(rows, cols)）
/// @param[in]  maxDim max(行数, 列数)（τ 的口径：τ = maxDim·eps·σ₁）
/// @param[out] out    判定结果（`err` 恒为 +inf；`cert` ∈ {BOUNDED, INCONCLUSIVE}）
/// @note 层内**唯一**的判定实现：秩判定入口与随机化 SVD 的 `rankDecision` 开关
///       共用它 ⇒ 两个入口的判定结果必然一致。
void DecideRank(const double* sigma, int64_t count, int64_t maxDim, XmLinalgRankResult* out);

/// 实对称特征值分解（层内私有入口：迭代预算可注入）
/// @param[in]  a                输入方阵视图（只读；要求实对称）
/// @param[in]  work             工作区缓冲（至少容纳 `XmLinalg_EigenQuery` 报告的
///                             字数；可为 NULL ⇒ 由实现内部分配）
/// @param[out] result           结果结构（**失败时一个字段都不写**）
/// @param[in]  maxStepsPerValue 每个特征值的 QL 步数上限（< 0 视作 0）
/// @return XmStatus 成功返回 XM_OK；未完全收敛返回 XM_CONVERGENCE（不写出参）
/// @note **为什么留这个层内入口**：公共面不暴露"迭代预算"（公共面变更须负责人裁定），
///       但「未收敛 ⇒ XM_CONVERGENCE 且不写出参」这条契约必须能被**确定性**触发
///       （D-71）⇒ 白盒测试用本入口注入极小预算；公共入口 `XmLinalg_SymEigen`
///       = 本入口 + 层内默认预算（公共面因此零变化）。
XmStatus SymEigenImpl(const XmMatrixView* a, void* work, XmLinalgEigenResult* result,
                       int64_t maxStepsPerValue);

/// 非对称特征值分解（实 Schur 路径；层内私有入口：迭代预算可注入）
/// @param[in]  a                  输入方阵视图（只读；**不要求对称**）
/// @param[in]  work               工作区缓冲（至少容纳 2·n² + 6·n 个 double；
///                                 可为 NULL ⇒ 由实现内部分配）
/// @param[out] result             结果结构（**失败时一个字段都不写**）
/// @param[in]  maxStepsPerBlock   每个活动块的 QR 步数上限（< 0 视作 0）
/// @param[out] schurOut           Schur 形式 T（n×n 行主序；可为 NULL ⇒ 不输出）
/// @param[out] transformOut       相似变换 Q（n×n 行主序；`A ≈ Q·T·Q⁻¹`；可为 NULL
///                                 ⇒ 不输出）
/// @return XmStatus 成功返回 XM_OK；未收敛返回 XM_CONVERGENCE（不写出参）
/// @note **为什么暴露 T 与 Q**：相似性残差 `‖A·Q − Q·T‖` 是本路径的**主判据**
///       （07 篇 §6 锚点 44），而公共面**不返回** Schur 形式与变换（D-73 ⑦：公共面
///       最小化）⇒ 该判据只能由**白盒**断言验证 ⇒ 本入口给白盒测试留出口。
/// @note **为什么留这个层内入口**：与 `SymEigenImpl` 同理 —— 「未收敛 ⇒
///       XM_CONVERGENCE 且不写出参」必须能被**确定性**触发（D-71 / D-73 ⑤）⇒
///       预算作层内私有形参，公共面零变化。
XmStatus NonsymEigenImpl(const XmMatrixView* a, void* work, XmLinalgNonsymResult* result,
                         int64_t maxStepsPerBlock, double* schurOut, double* transformOut);

} /* namespace linalg */
} /* namespace xm */

#endif /* XMATH_LINALG_INTERNAL_XMI_LINALG_H */
