/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   NonsymEigen.cpp
 *  模块:   linalg（L3 稠密线性代数） / eigen（非对称特征值 = 实 Schur 分解）
 *  职责:   非对称矩阵的实 Schur 分解：平衡 → 上 Hessenberg 化 → Francis 双移位
 *          隐式 QR 迭代 ⇒ 准三角 Schur 形式 + 复特征值（以实部 / 虚部成对给出）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 三步流程与"为什么是这个顺序"**：① **平衡**（Parlett–Reinsch 对角缩放，
 *      缩放因子**取 2 的幂** ⇒ 缩放本身不引入额外舍入）② **上 Hessenberg 化**
 *      （Householder 相似变换，累积 U）③ **实 Schur 分解**（**Francis 双移位**隐式
 *      QR 迭代 ⇒ 准三角 T = 上三角 + 1×2 块，累积 V）。
 *      ⚠ **平衡这一步的出处是「外推」**：仓内可核的同款表述（07 篇 §4.5.1 / §4.9 在
 *      **LU / QR** 语境引用「`01_研究/02 篇 §L3`『已知陷阱①』：条件数爆炸 ⇒ 标准做法
 *      是先做平衡与缩放」）**其原文作用域是 LU / QR** ⇒ 把它用到**特征值路径属外推**
 *      （D-73 ② 要求如实登记，不伪称有直接出处）。
 *      ⚠ **为什么是双移位而不是单移位**：实矩阵可能有复特征值 ⇒ 实单移位要么只能走
 *      复数算术（本仓公共面**无复数标量类型**），要么在实算术下丢掉一半信息且中间量
 *      可能无界；Francis 双移位保证**全程实运算**且中间量有界（D-73 ②）。
 *      ⇒ **不与实对称路径共用实现**：对称走 Householder 三对角化 + 隐式移位 QL
 *      （07 篇 §4.5.1）⇒ 算法结构、收敛判据、误差口径全不同 ⇒ 「同一算法多档同一
 *      骨架」纪律在此**不适用**（03 篇 §1 约束的是「同一算法」，不是「同一问题」）。
 *
 *      **R2 ★ 误差界是「后向尺度」，不是前向界**：Hessenberg 化与 QR 迭代都是**后向
 *      稳定**算法 ⇒ 计算所得 T 满足 `T = Qᵀ·A·Q + E`，`‖E‖ ≤ c·eps·‖A‖_inf·f(n)`；
 *      但非对称谱的**前向误差不由后向误差控制**（亏特征值时特征值扰动量级是
 *      `‖E‖^{1/m}` 而不是 `‖E‖`）⇒ 本文件**只**报后向尺度，且**不**用 Weyl 型谱变差
 *      界把它读成"特征值对应距离"（该断言在一般矩阵上**不成立**：**反例（可复算）**
 *      `A = [[2,1],[0,2]]`（亏特征值）、`E = ε·[[0,0],[1,0]]`（`‖E‖₂ = ε`）⇒ `A+E` 的
 *      特征值为 `2 ± √ε` ⇒ **特征值移动量级是 `√ε`**；★ **倍数口径**：`δ` 按**实现
 *      口径**取值 —— `c = 64`、`f(n) = n`、`eps = DBL_EPSILON = 2^-52`、`‖A‖_inf = 3`
 *      ⇒ `δ = c · eps · ‖A‖_inf · f(n) = 64 · 2^-52 · 3 · 2 = 8.5265e-14`
 *      ⇒ `ε = 1e-8` ⇒ 移动 `1e-4` ⇒ **是 `δ` 的 1.173e9 倍**；
 *      `ε = 1e-12` ⇒ 1.173e7 倍；`ε = 1e-16` ⇒ 1.173e5 倍 ⇒ 见公共头 R2）。
 *      ★ **零值分支（`cert` 档位）**：`‖A‖_inf = 0` ⇒ `A = 0` ⇒ 全部特征值为 0 ⇒
 *        `err = {0, 0}` ⇒ 按 03 篇 §3.1「两者皆 0 表示『精确』」+「**上界为 0 ⇒
 *        必须 EXACT**」⇒ 此时 `cert = XM_CERT_EXACT`（**不是** `XM_CERT_BOUNDED`）⇒
 *        ⇒ **不能**用「把 `rel` 取非零」规避（`|value| = 0` ⇒ `rel·|value| ≡ 0`）。
 *
 *      **R2b ★★ Francis 双移位的两条结构事实（本路径的成败关键，写死以免回退）**：
 *      ① **首个反射子必须是 3 元素 Householder**：双移位多项式 `p(z) = z² − s·z + t`
 *         的 `p(H)·e_M` 在上 Hessenberg 结构下有**三个**非零分量（M、M+1、M+2）
 *         ⇒ 只取前两个分量构造反射子**消不掉第三个** ⇒ 隐式 Q 定理的等价条件**不成立**
 *         ⇒ 算出的特征值是错的、相似性残差会大到离谱（本版开发中实测：残差 6.16
 *         对容差 2.44e−13）。② **追赶也必须是 3 元素反射子**：首个反射子的右乘会在
 *         **列 M** 留下**两个**超出次对角线的元素（宽度为 2 的 bulge）⇒ 追赶反射子
 *         必须**同时**消掉两个 ⇒ 也是 3 元素（`NR = min(3, m−k+1)`）。
 *      ⚠ **首反射子对列 M−1 的扰动**：3 元素反射子从左作用到列 M−1 会**多出两个**
 *         舍入量级的元素 ⇒ 故起点 M 逐行下移搜索「扰动可忽略」的那一行；取到 M = l
 *         时**完全不写**列 l−1（那是与上一个已收敛块的接口 ⇒ 绝不能扰动）。
 *
 *      **R3 位级可复现的四处固定约定**（D-73 ⑥，缺一则 03 篇 §6 落空）：
 *      ① Householder 反射向量**首个非零分量为正**（本实现取 `v[0] = 1` 规范 ⇒ 首
 *      分量恒为正；反射阵 `I − tau·v·vᵀ` 对 `v → −v` **不变** ⇒ 该约定**不改变任何
 *      数值结果**，只固定存储形态）；② Francis 双移位的选根固定为「取使 |s| ≤ |t| 的
 *      那对」—— 本实现**不显式选根**：双移位以**对称多项式** `p(z) = z² − s·z + t`
 *      （`s = λ₁+λ₂`、`t = λ₁·λ₂`）进入计算 ⇒ 选根顺序**不影响**结果 ⇒ 满足该约定
 *      的实质要求；★ **实现口径**：双移位多项式**只由活动块尾 2×2 的 (tr, det) 决定**
 *      （`s = 2·tr`、`t = tr² + det`）⇒ 实现里**不存在任何选根自由度**；③ 平衡的
 *      缩放因子**取 2 的幂**；④ 输出特征值排序固定为 **(实部升序, 虚部升序)**，复共
 *      轭对**只输出虚部 ≥ 0 的那一个**。
 *
 *      **R4 未收敛 ⇒ XM_CONVERGENCE 且一个字段都不写**（与 D-71 同一口径）：QR 迭代
 *      超预算 ⇒ 活动块尚未分开 ⇒ 当下的准三角元**不是**特征值 ⇒ 不得当"近似结果"交出
 *      （03 篇 §5.1.1）⇒ ⇒ 也**不出现** `XM_CERT_INCONCLUSIVE`（D-73 ④）。
 *      ★ **块结构（自底向上）**：活动块右端 `m` 固定，反复做双移位步直到块的左端出现
 *      「可忽略」的次对角元 ⇒ 该 1×1 / 2×2 块收敛 ⇒ 令 `m = l−1` 继续处理上面的块 ⇒
 *      **已收敛的下部区域不再被扰动**（每次变换都限制在当前块内）。
 *      ★ **分裂判据**：次对角元「相对小」**不足以**判分裂（`[[a,b],[c,d]]` 在 `c` 小
 *      而 `b` 大时特征值是 `a ± √(bc)` ⇒ 拆开会丢掉 `√(bc)`）⇒ 故另用「两个非对角元
 *      中较小的那个相对对角元也可忽略」的保守判据。
 *
 *      **R5 相似性残差是本路径的主判据**：本文件保证 `A ≈ Q·T·Q⁻¹`，其中
 *      `Q = D·(U·V)`（D 为平衡的对角阵）⇒ 白盒断言据此核对
 *      `‖A·Q − Q·T‖_inf ≤ 64·eps·‖A‖_inf·n`（07 篇 §6 锚点 44）。
 *------------------------------------------------------------------------------
 *  依赖:   linalg/eigen、linalg/internal/XmI_Linalg.h
 *  导出:   XmLinalg_NonsymEigen；层内私有：xm::linalg::NonsymEigenImpl
 *  不变量: 输出的 (realParts, imagParts) 按 (实部升序, 虚部升序) 排列、复共轭对只
 *          出现虚部 ≥ 0 的那一个；失败路径不写出参；未收敛 ⇒ XM_CONVERGENCE 且不写
 *          出参；平衡后的工作副本满足 mat = D⁻¹·A·D（D 的对角元为 2 的幂）
 *  线程:   reentrant（无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-24  rev5  ★ **迭代失败出口按「成因」分类**（与实对称路径同口径）：
 *                      新增层内助手 `NonConvergenceExit` ⇒ 迭代失败时若工作副本 / 累计
 *                      变换已含非有限值 ⇒ 报 `XM_NUMERIC`（数值失效），否则报
 *                      `XM_CONVERGENCE`。★ **此前**：NaN 会沿追赶路径的「显式写零」产生
 *                      假分裂 ⇒ 先撞上 `XM_CONVERGENCE` 出口 ⇒ 码是**偶然**得对，不是
 *                      **必然**得对（实测：极端量级输入 1e200 恰好报 `XM_NUMERIC`，
 *                      但那是路径巧合，换个形态就可能报成 `XM_CONVERGENCE`）。
 *                      ★ **公共面未变**：签名 / 枚举值 / 结构体字段**一字未动**
 *                      ⇒ **ABI 零漂移**（公共头只补了 @retval 的优先级说明）。
 *      2026-10-24  rev4  ★ **删除一处「恒假的死代码」并如实登记其不可达性**：
 *                      原 `ws.Capacity() < words` 检查（意图是「工作区不足 ⇒
 *                      XM_BAD_PARAM」）**恒假** —— `Workspace::Init` 在调用方给缓冲时把
 *                      **容量**直接记成**请求量** ⇒ `Capacity()` 恒等于请求量 ⇒ C ABI
 *                      层**无法**判定「调用方缓冲真的不够」⇒ 该失败语义在本仓**不可达**
 *                      ⇒ 删除该死分支 + 写明原因（AGENTS.md §5「诚实登记」）。
 *                      ★ **本次只改注释与一段死代码**：签名 / 枚举值 / 结构体字段**一字
 *                      未动** ⇒ **ABI 零漂移**。
 *      2026-10-24  rev3  ★ **零值分支的 `cert` 档位修正**（D-73 ③ 与 03 篇 §3.1 的
 *                      一致性缺陷）：`‖A‖_inf = 0` ⇒ `A = 0` ⇒ `err = {0,0}` ⇒ 按
 *                      03 篇 §3.1「上界为 0 ⇒ 必须 EXACT」⇒ `cert` 由**无条件**
 *                      `XM_CERT_BOUNDED` 改为**零值分支给 `XM_CERT_EXACT`**（未收敛
 *                      分支不受影响）。同时把反例倍数改成**可复算**口径（写明
 *                      `c = 64` / `f(n) = n` / `eps = 2^-52` / `‖A‖_inf = 3` ⇒
 *                      `δ = 8.53e-14` ⇒ 移动量 `1e-4` 是 `δ` 的 **1.2e9** 倍）。
 *      2026-10-24  rev2  ★ **Francis 双移位步返工（关键修正）**：首反射子与追赶反射子
 *                      改为 **3 元素** Householder（`p(H)·e_M` 有三个非零分量；bulge
 *                      宽度为 2）⇒ 此前用 2 元素反射子使隐式 Q 定理的等价条件不成立
 *                      ⇒ 特征值错误、相似性残差 6.16（容差 2.44e−13）。同时：主循环
 *                      改为「自底向上逐块收敛」结构（块内迭代 → 块收敛 → 移位）；
 *                      分裂判据改为「次对角元 + 两个非对角元中较小者」的保守判据；
 *                      双移位多项式只存 (s, t)（无选根自由度）；**修正排序比较函数
 *                      `KeyLess` 的分支写反**（此前排成降序）。
 *      2026-10-24  rev1  初版（D-73：非对称特征值第一版 —— 平衡 + 上 Hessenberg 化
 *                      + Francis 双移位隐式 QR 迭代 ⇒ 实 Schur 形式）
 *============================================================================*/

#include "XMath/Linalg/Eigen.h"

#include "../Internal/XmI_Linalg.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>

namespace {

using xm::linalg::IsZero;
using xm::linalg::ScaledHypot;
using xm::linalg::ScaledNorm2;
using xm::linalg::Workspace;

/// 后向尺度常数 c：err.abs = c·eps·n·‖A‖_inf（D-73 ③；与 07 篇 §6 锚点 44 的
/// 相似性残差容差**同口径** ⇒ 报出的界恰是残差判据的允许量）
const double kNonsymBoundC = 64.0;

/// 每个活动块的 QR 步数上限（超出 ⇒ 判未收敛 ⇒ XM_CONVERGENCE）
const int64_t kNonsymMaxStepsPerBlock = 60;

/// 异常移位的触发周期：同一活动块内每连续这么多次**未分裂**的 QR 步 ⇒ 改用异常移位
/// @note 周期取 10：异常移位的根**远离谱** ⇒ 只在停滞期注入，避免常态下偏离谱太远而
///       拖慢收敛；与经典 Francis 双移位实现的取值一致。
const int64_t kNonsymExceptionalEvery = 10;

/// 分裂判据的绝对下限（防止在「整个块都是极小量级」时误判）
/// @note 取 `DBL_MIN·(n/eps)`：与经典实现同口径 —— 次对角元小到 `DBL_MIN` 量级时，
///       任何相对判据都失去意义 ⇒ 直接当作可忽略。
double SplitFloor(int64_t n)
{
    return std::numeric_limits<double>::min() * (static_cast<double>(n) / XM_REAL_EPSILON);
}

/// 输出数组（裸指针）是否落在输入视图的存储区间内（别名检查，07 篇 §2.1）
/// @note 用 `std::less` 的全序比较指针：它是标准库唯一保证对**无关指针**也给出一致
///       全序的写法（22 篇 §6 禁 `reinterpret_cast` ⇒ 不能按字节地址比较）。
bool OutputOverlapsInput(const XmMatrixView* a, const double* out)
{
    if ((a == nullptr) || (out == nullptr) || (a->data == nullptr)) {
        return false;
    }
    if ((a->rows <= 0) || (a->cols <= 0)) {
        return false;
    }
    const int64_t span = ((a->rows - 1) * a->rowStride) + ((a->cols - 1) * a->colStride);
    const std::less<const double*> less;
    const double* aBegin = a->data;
    const double* aEnd = a->data + span;
    if (less(aEnd, out)) {
        return false; /* 输入完全在输出之前 */
    }
    if (less(out, aBegin)) {
        return false; /* 输出完全在输入之前 */
    }
    return true;
}

/// Householder 反射向量（`v[0] = 1` 规范 ⇒ 首个非零分量恒为正，D-73 ⑥①）
/// @param[in,out] x   输入向量（长度 len；`x[0]` 被改写为 beta）
/// @param[out]    v   反射向量（长度 len；`v[0] = 1`）
/// @param[out]    tau 反射系数（0 ⇒ 恒等反射）
/// @return beta（反射后首元素的取值）
/// @note **为什么用 `v[0] = 1` 规范**：它是 Householder 反射的**标准**存储形式 ⇒
///       应用时只需一次除法；且 `v[0] = 1 > 0` ⇒ 「首个非零分量为正」自动成立。
/// @note 反射阵 `H = I − tau·v·vᵀ` 对 `v → −v` **不变** ⇒ 该符号约定**不改变任何
///       数值结果**，只固定存储形态（位级可复现的形式要求）。
double MakeReflector(double* x, int64_t len, double* v, double& tau)
{
    v[0] = 1.0;
    if (len < 2) {
        tau = 0.0;
        return x[0];
    }
    /* ‖x_tail‖₂：缩放求和（避免尾部平方溢出/下溢，03 篇 §5.3） */
    double tmax = 0.0;
    for (int64_t i = 1; i < len; ++i) {
        const double a = std::fabs(x[i]);
        if (a > tmax) {
            tmax = a;
        }
    }
    double xnorm = 0.0;
    if (!IsZero(tmax)) {
        double ssq = 0.0;
        for (int64_t i = 1; i < len; ++i) {
            const double t = x[i] / tmax;
            ssq += t * t;
        }
        xnorm = tmax * std::sqrt(ssq);
    }
    if (IsZero(xnorm)) {
        tau = 0.0;
        return x[0]; /* 尾部全零 ⇒ 恒等反射 */
    }
    const double alpha = x[0];
    const double scale = (std::fabs(alpha) > xnorm) ? std::fabs(alpha) : xnorm;
    const double a = alpha / scale;
    const double b = xnorm / scale;
    /* beta = −sign(alpha)·√(alpha² + ‖x_tail‖²)：alpha ≥ 0 取负号 ⇒ beta 与 alpha
     * 异号 ⇒ v 的分母 alpha − beta 无相消（Householder 的标准稳定构造） */
    const double beta = ((alpha >= 0.0) ? -1.0 : 1.0) * scale * std::sqrt((a * a) + (b * b));
    tau = 1.0 - (alpha / beta);
    const double denom = alpha - beta;
    for (int64_t i = 1; i < len; ++i) {
        v[i] = x[i] / denom;
    }
    x[0] = beta;
    return beta;
}

/// 从左施加反射：mat[r0..r1, c0..c1] ← (I − tau·v·vᵀ)·mat[r0..r1, c0..c1]
/// @param[in,out] mat 行主序矩阵（行距 ld）
/// @param[in]     ld  行距（元素个数）
/// @param[in]     r0  反射作用的起始行
/// @param[in]     r1  反射作用的结束行（`v` 的长度 = r1 − r0 + 1）
/// @param[in]     c0  起始列
/// @param[in]     c1  结束列
/// @param[in]     v   反射向量（长度 = r1 − r0 + 1）
/// @param[in]     tau 反射系数
/// @note 归约顺序固定为下标递增（03 篇 §6.2）⇒ 位级可复现。
void ApplyLeft(double* mat, int64_t ld, int64_t r0, int64_t r1, int64_t c0, int64_t c1,
               const double* v, double tau)
{
    if (IsZero(tau)) {
        return;
    }
    const int64_t len = r1 - r0 + 1;
    for (int64_t j = c0; j <= c1; ++j) {
        double s = 0.0;
        for (int64_t k = 0; k < len; ++k) {
            s += v[k] * mat[((r0 + k) * ld) + j];
        }
        s *= tau;
        for (int64_t k = 0; k < len; ++k) {
            mat[((r0 + k) * ld) + j] -= s * v[k];
        }
    }
}

/// 从右施加反射：mat[r0..r1, c0..c1] ← mat[r0..r1, c0..c1]·(I − tau·v·vᵀ)
/// @param[in,out] mat 行主序矩阵（行距 ld）
/// @param[in]     ld  行距（元素个数）
/// @param[in]     r0  起始行
/// @param[in]     r1  结束行
/// @param[in]     c0  反射作用的起始列（`v` 的长度 = c1 − c0 + 1）
/// @param[in]     c1  反射作用的结束列
/// @param[in]     v   反射向量（长度 = c1 − c0 + 1）
/// @param[in]     tau 反射系数
/// @note 归约顺序固定为下标递增（03 篇 §6.2）⇒ 位级可复现。
void ApplyRight(double* mat, int64_t ld, int64_t r0, int64_t r1, int64_t c0, int64_t c1,
                const double* v, double tau)
{
    if (IsZero(tau)) {
        return;
    }
    const int64_t len = c1 - c0 + 1;
    for (int64_t i = r0; i <= r1; ++i) {
        double s = 0.0;
        for (int64_t k = 0; k < len; ++k) {
            s += mat[(i * ld) + (c0 + k)] * v[k];
        }
        s *= tau;
        for (int64_t k = 0; k < len; ++k) {
            mat[(i * ld) + (c0 + k)] -= s * v[k];
        }
    }
}

/// 求使行 / 列的非对角范数尽量平衡的 **2 的幂**指数
/// @param[in] r 行 i 的非对角绝对值和
/// @param[in] c 列 i 的非对角绝对值和
/// @return 指数 k（缩放因子 f = 2^k）
/// @note **为什么用指数而不是直接算 f**：缩放 `mat[i][j] /= f` 要求 f **精确**是 2 的
///       幂（否则平衡这一步自己就引入舍入，污染后向误差预算；D-73 ⑥③）⇒ 用
///       `frexp` 取出 r、c 的二进制指数（**精确**，无舍入）⇒ 只比较指数与尾数 ⇒
///       完全不依赖 `log2`（跨平台 libm 差异会破坏位级可复现，03 篇 §6）。
/// @note **为什么这样选 k**：缩放后行范数 = r/f、列范数 = c·f ⇒ 二者平衡当且仅当
///       `f² ≈ r/c` ⇒ 即 `2^{2k} ≈ r/c`；尾数比 `mR/mC ∈ (0.5, 2]` ⇒ 只需在
///       `floor(s/2) − 1 … floor(s/2) + 1` 三个候选里挑偏差最小者（s = eR − eC）。
/// @note 指数被**夹在 [−500, 500]**（f ∈ [3e−151, 3e150]）⇒ 极端量级差下缩放本身
///       不会溢出（否则 `mat[j][i] * f` 可能溢出成 Inf）。
int64_t BalanceExponent(double r, double c)
{
    int eR = 0;
    int eC = 0;
    const double mR = std::frexp(r, &eR);
    const double mC = std::frexp(c, &eC);
    const int64_t s = static_cast<int64_t>(eR) - static_cast<int64_t>(eC);
    const double base = mR / mC;
    const int64_t mid = static_cast<int64_t>(std::floor(static_cast<double>(s) / 2.0));
    int64_t bestK = mid;
    double bestDev = 0.0;
    for (int64_t d = -1; d <= 1; ++d) {
        const int64_t k = mid + d;
        if ((k < -500) || (k > 500)) {
            continue;
        }
        const double ratio = base * std::ldexp(1.0, static_cast<int>(s - (2 * k)));
        const double dev = (ratio > 1.0) ? ratio : (1.0 / ratio);
        if ((d == -1) || (dev < bestDev)) {
            bestDev = dev;
            bestK = k;
        }
    }
    return bestK;
}

/// Parlett–Reinsch 平衡（对角缩放；缩放因子取 **2 的幂** ⇒ 缩放不引入额外舍入）
/// @param[in,out] mat 工作副本（就地平衡）
/// @param[out]    bal 对角缩放因子（bal[i] = 2^k；平衡后 mat = D⁻¹·mat·D）
/// @note **为什么缩放因子取 2 的幂**：2 的幂的乘除**精确** ⇒ 平衡这一步不污染后向
///       误差预算（D-73 ⑥③）。
/// @note **实现口径**：对每个 i 取行 / 列的非对角绝对值和 r、c，选出使 `r/f` 与
///       `c·f` 尽量平衡的 2 的幂 f ⇒ 若缩放确实改善了失衡度才施加（否则不动，避免
///       无谓的舍入）。
/// @note **不变式**：对角元**不参与**缩放（mat[i][i] 保持不变）⇒ 与
///       `D⁻¹·mat·D` 的对角元不变一致。
void BalanceMatrix(double* mat, int64_t n, double* bal)
{
    for (int64_t i = 0; i < n; ++i) {
        double r = 0.0;
        double c = 0.0;
        for (int64_t j = 0; j < n; ++j) {
            if (j == i) {
                continue;
            }
            c += std::fabs(mat[(j * n) + i]);
            r += std::fabs(mat[(i * n) + j]);
        }
        if (IsZero(c) || IsZero(r)) {
            continue; /* 该行或该列的非对角部分全零 ⇒ 无需平衡 */
        }
        const int64_t k = BalanceExponent(r, c);
        if (k == 0) {
            continue; /* f = 1 ⇒ 无需缩放 */
        }
        const double f = std::ldexp(1.0, static_cast<int>(k));
        if ((f <= 0.0) || !(f < std::numeric_limits<double>::infinity())) {
            continue; /* 缩放因子越界（极端量级差）⇒ 保持原状（诚实降级） */
        }
        /* 只有失衡度确实改善时才施加缩放 */
        const double before = (r > c) ? (r / c) : (c / r);
        const double rowAfter = r / f;
        const double colAfter = c * f;
        const double after = (rowAfter > colAfter) ? (rowAfter / colAfter) : (colAfter / rowAfter);
        if (!(after < before)) {
            continue;
        }
        for (int64_t j = 0; j < n; ++j) {
            if (j == i) {
                continue;
            }
            mat[(i * n) + j] /= f;
            mat[(j * n) + i] *= f;
        }
        bal[i] *= f;
    }
}

/// 上 Hessenberg 化（Householder 相似变换）：mat ← Uᵀ·mat·U（mat 变为上 Hessenberg）
/// @param[in,out] mat 工作副本（就地 Hessenberg 化；行主序，行距 n）
/// @param[in,out] q   累计正交阵（q ← q·U；行主序，行距 n）
/// @param[out]    v   反射向量工作区（长度 ≥ n）
/// @param[out]    w   反射输入工作区（长度 ≥ n）
/// @note **填充（fill）的去向**：第 k 步的右乘会在**列 k+1** 的第 k+3 行以下留下
///       填充 ⇒ 它恰是**第 k+1 步**要清零的那一列 ⇒ 每步清掉上一步的填充 ⇒ 循环
///       结束后矩阵**确为**上 Hessenberg（这是该算法的标准结构事实）。
/// @note **归约顺序固定**（全部按下标递增串行累加，03 篇 §6.2）⇒ 位级可复现。
void HessenbergReduce(double* mat, double* q, int64_t n, double* v, double* w)
{
    for (int64_t i = 0; i < n * n; ++i) {
        q[i] = 0.0;
    }
    for (int64_t i = 0; i < n; ++i) {
        q[(i * n) + i] = 1.0;
    }
    for (int64_t k = 0; k + 2 < n; ++k) {
        const int64_t len = n - k - 1;
        for (int64_t i = 0; i < len; ++i) {
            w[i] = mat[((k + 1 + i) * n) + k];
        }
        double tau = 0.0;
        MakeReflector(w, len, v, tau);
        if (IsZero(tau)) {
            continue; /* 该列下方已是零 ⇒ 无需反射 */
        }
        /* 从左：行 k+1..n−1，列 k..n−1（列 k 是被清零的那一列） */
        ApplyLeft(mat, n, k + 1, n - 1, k, n - 1, v, tau);
        /* 从右：全部行，列 k+1..n−1（相似变换的右半边） */
        ApplyRight(mat, n, 0, n - 1, k + 1, n - 1, v, tau);
        /* 累计 q ← q·U */
        ApplyRight(q, n, 0, n - 1, k + 1, n - 1, v, tau);
        /* 显式写零：反射后的这些元素理论值为 0 ⇒ 写精确 0 可少带一份舍入 */
        for (int64_t i = k + 2; i < n; ++i) {
            mat[(i * n) + k] = 0.0;
        }
    }
}

/// Francis 双移位多项式的实系数：`p(z) = z² − s·z + t`
/// @note **为什么只存 (s, t) 而不存两个根**：`s = λ₁+λ₂`、`t = λ₁·λ₂` 对 λ₁、λ₂ **对称**
///       ⇒ 双移位以**对称多项式**进入计算 ⇒ **选根顺序不影响结果** ⇒ 实现里**不存在**
///       任何选根自由度 ⇒ 天然满足 D-73 ⑥②「选根固定」的实质要求（且位级可复现）。
struct ShiftPoly {
    double s; ///< 一次项系数（λ₁ + λ₂）
    double t; ///< 常数项（λ₁ · λ₂）
};

/// 由活动块尾 2×2（或异常移位）构造双移位多项式
/// @param[in]  h    上 Hessenberg 工作副本
/// @param[in]  n    阶数
/// @param[in]  m    活动块右端下标
/// @param[in]  mode 0 = 尾 2×2 的特征值；1 = 异常移位
/// @param[out] poly  多项式系数 (s, t)
/// @return false = 该 2×2 全零 ⇒ 移位退化
/// @note **为什么不解二次方程**：2×2 的特征值由 (tr, det) 唯一确定，而
///       `s = 2·tr`、`t = tr² + det` 对两个根**对称** ⇒ 无需（也不应）显式选根。
/// @note **缩放**：先按 `S = |a|+|b|+|c|+|d|` 归一再算 (tr, det) ⇒ 避免 2×2 元素量级
///       悬殊时 `det` 溢出 / 下溢；最后乘回 `S`、`S²` 还原量纲。
/// @note **异常移位**：构造 `[[h11, −0.4375σ],[σ, h11]]`（`σ` = 尾部的次对角元模）⇒ 其
///       判别式 `0.4375σ² > 0` ⇒ 给出一对**复**共轭根 ⇒ 专治「谱全实时双移位停滞」。
bool ComputeShiftPoly(const double* h, int64_t n, int64_t m, int mode, ShiftPoly& poly)
{
    double a = 0.0;
    double b = 0.0;
    double c = 0.0;
    double d = 0.0;
    if (mode == 0) {
        a = h[((m - 1) * n) + (m - 1)];
        b = h[((m - 1) * n) + m];
        c = h[(m * n) + (m - 1)];
        d = h[(m * n) + m];
    } else {
        double sig = std::fabs(h[(m * n) + (m - 1)]);
        if (m >= 2) {
            sig += std::fabs(h[((m - 1) * n) + (m - 2)]);
        }
        const double h11 = (0.75 * sig) + h[(m * n) + m];
        a = h11;
        b = -0.4375 * sig;
        c = sig;
        d = h11;
    }
    const double scale = std::fabs(a) + std::fabs(b) + std::fabs(c) + std::fabs(d);
    if (IsZero(scale)) {
        return false;
    }
    const double a1 = a / scale;
    const double b1 = b / scale;
    const double c1 = c / scale;
    const double d1 = d / scale;
    const double tr = 0.5 * (a1 + d1);
    const double det = ((a1 - tr) * (d1 - tr)) - (b1 * c1);
    poly.s = 2.0 * tr * scale;
    poly.t = ((tr * tr) + det) * scale * scale;
    return true;
}

/// Francis 双移位隐式 QR 步（活动块 [l, m]）
/// @param[in,out] h   上 Hessenberg 工作副本（就地更新）
/// @param[in,out] q   累计正交阵（q ← q·(本步的全部反射)）
/// @param[in]     n   阶数（≥ 3；活动块至少 3 阶时才会调用）
/// @param[in]     l   活动块左端
/// @param[in]     m   活动块右端
/// @param[in]     poly 双移位多项式 (s, t)
/// @param[out]    v   反射向量工作区（长度 ≥ 3）
/// @param[out]    w   反射输入工作区（长度 ≥ 3）
/// @return false = 双移位向量退化（本步无推进）
/// @note ★ **首反射子必须是 3 元素 Householder**：双移位多项式 `p(z) = z² − s·z + t` 的
///       `p(H)·e_M` 在上 Hessenberg 结构下有**三个**非零分量（M、M+1、M+2）⇒ 只取前两个
///       分量构造反射子**消不掉第三个** ⇒ 隐式 Q 定理的等价条件不成立 ⇒ **算出的特征值
///       是错的**（且相似性残差会大到离谱）。三个分量分别是
///       `v₁ = h_{M+1,M}·h_{M,M+1} + h_{MM}² − s·h_{MM} + t`、
///       `v₂ = h_{M+1,M}·(h_{MM} + h_{M+1,M+1} − s)`、`v₃ = h_{M+1,M}·h_{M+2,M+1}`。
/// @note ★ **追赶也用 3 元素反射子**：首个反射子的右乘会在**列 M** 留下**两个**超出次对角线
///       的元素（宽度为 2 的 bulge）⇒ 追赶反射子必须**同时**消掉两个 ⇒ 也是 3 元素。
/// @note **起点 M 的选取**：首个反射子会扰动列 M−1（其首元素变成 `h·(1 − τ)`，并产生两个
///       舍入量级的额外元素）⇒ 故在 [l, m−2] 里自下而上找**扰动可忽略**的那一行；
///       找不到就取 l（此时列 l−1 是与前一个已收敛块的接口 ⇒ **绝不能**扰动）。
bool FrancisStep(double* h, double* q, int64_t n, int64_t l, int64_t m, const ShiftPoly& poly,
                 double* v, double* w)
{
    /* 缩放基准 σ：把活动块压到 O(1) ⇒ `h²` 量级的中间量既不溢出也不下溢 */
    double sigma = 0.0;
    for (int64_t i = l; i <= m; ++i) {
        for (int64_t j = l; j <= m; ++j) {
            const double t = std::fabs(h[(i * n) + j]);
            if (t > sigma) {
                sigma = t;
            }
        }
    }
    if (IsZero(sigma)) {
        return false;
    }
    /* ★ **一律用「除以 σ」而不是「乘以 1/σ」**：`1/σ` 在 σ 极小（分母数）时会溢出成
     * Inf、在 σ 极大时会下溢成分母数 ⇒ 两者都会把中间量打坏（NaN 或丢精度）⇒ 直接除。 */
    const double sScaled = poly.s / sigma;
    const double tScaled = (poly.t / sigma) / sigma;

    /* ① 选双移位起点 M（在 [l, m−2] 里自下而上找扰动可忽略的行） */
    int64_t start = l;
    double v0 = 0.0;
    double v1 = 0.0;
    double v2 = 0.0;
    bool haveVec = false;
    for (int64_t mm = m - 2; mm >= l; --mm) {
        const double hm = h[(mm * n) + mm] / sigma;
        const double h12 = h[(mm * n) + (mm + 1)] / sigma;
        const double h21 = h[((mm + 1) * n) + mm] / sigma;
        const double h22 = h[((mm + 1) * n) + (mm + 1)] / sigma;
        const double h32 = h[((mm + 2) * n) + (mm + 1)] / sigma;
        /* p(H)·e_mm 的三个分量（已除以 σ² ⇒ 方向不变，反射子方向不变） */
        v0 = (h21 * h12) + ((hm * hm) - (hm * sScaled)) + tScaled;
        v1 = h21 * ((hm + h22) - sScaled);
        v2 = h21 * h32;
        if (IsZero(std::fabs(v0) + std::fabs(v1) + std::fabs(v2))) {
            continue; /* 该行的多项式向量退化 ⇒ 换更小的起点 */
        }
        if (mm == l) {
            start = l;
            haveVec = true;
            break;
        }
        const double sub = std::fabs(h[(mm * n) + (mm - 1)]);
        const double diag = std::fabs(h[((mm - 1) * n) + (mm - 1)]) +
                            std::fabs(h[(mm * n) + mm]) +
                            std::fabs(h[((mm + 1) * n) + (mm + 1)]);
        if (sub * (std::fabs(v1) + std::fabs(v2)) <=
            (XM_REAL_EPSILON * std::fabs(v0)) * diag) {
            start = mm;
            haveVec = true;
            break;
        }
    }
    if (!haveVec) {
        return false; /* 全部起点都退化 */
    }

    /* ② 双移位步：K = start … m−1 */
    for (int64_t k = start; k <= m - 1; ++k) {
        int64_t nr = 3;
        if ((m - k + 1) < nr) {
            nr = m - k + 1;
        }
        if (k > start) {
            /* 追赶：从当前列 (k−1) 取 3 个分量构造反射子 */
            w[0] = h[(k * n) + (k - 1)];
            w[1] = h[((k + 1) * n) + (k - 1)];
            w[2] = (nr > 2) ? h[((k + 2) * n) + (k - 1)] : 0.0;
        } else {
            w[0] = v0;
            w[1] = v1;
            w[2] = (nr > 2) ? v2 : 0.0;
        }
        double tau = 0.0;
        MakeReflector(w, nr, v, tau); /* w[0] 被改写为 beta */
        /* 列 (k−1) 的显式写入（左右施加都**不**触及该列 ⇒ 需手工落地） */
        if (k > start) {
            h[(k * n) + (k - 1)] = w[0];
            h[((k + 1) * n) + (k - 1)] = 0.0;
            if (nr > 2) {
                h[((k + 2) * n) + (k - 1)] = 0.0;
            }
        } else if (start > l) {
            /* 首反射子的精确效果（首元素）；其余两个元素是舍入量级 ⇒ 保持为 0 */
            h[(k * n) + (k - 1)] *= (1.0 - tau);
        }
        /* 从左：行 k…k+nr−1，列 k…n−1（相似变换的左半边） */
        ApplyLeft(h, n, k, k + nr - 1, k, n - 1, v, tau);
        /* 从右：全部行，列 k…k+nr−1（相似变换的右半边） */
        ApplyRight(h, n, 0, n - 1, k, k + nr - 1, v, tau);
        /* 累计 q ← q·(本步反射) */
        ApplyRight(q, n, 0, n - 1, k, k + nr - 1, v, tau);
    }
    return true;
}

/// 自底向上查找活动块的**分裂点**（次对角元可忽略的位置）
/// @param[in] h    上 Hessenberg 工作副本
/// @param[in] n    阶数
/// @param[in] m    搜索上界（活动块右端）
/// @param[in] tiny 绝对下限（极小量级下的兜底判据）
/// @return 分裂点下标 k（`h[k][k−1]` 可忽略）；无分裂点 ⇒ 0
/// @note **为什么要用「保守判据」而不是只看次对角元本身**：`h[k][k−1]` 小**不等于**块
///       `[[a,b],[c,d]]` 可拆成两个 1×1：若 `b` 很大而 `c` 只是「相对小」，
///       特征值是 `a ± √(bc)` ⇒ 拆开会丢掉 `√(bc)` 这一项（可能是 O(1)）⇒ **必须**再要求
///       「两个非对角元中较小的那个相对对角元也可忽略」。
/// @note 判据形式与经典实现同源（Ahues–Tisseur 型）：`min(|c|,|b|)·max(|c|,|b|)/S`
///       ≤ `eps·min(|d|,|a−d|)·max(|d|,|a−d|)/S`，其中 `S = max(|d|,|a−d|) + max(|c|,|b|)`。
int64_t FindSplitIndex(const double* h, int64_t n, int64_t m, double tiny)
{
    for (int64_t k = m; k >= 1; --k) {
        const double sub = std::fabs(h[(k * n) + (k - 1)]);
        if (sub <= tiny) {
            return k;
        }
        double scale = std::fabs(h[((k - 1) * n) + (k - 1)]) + std::fabs(h[(k * n) + k]);
        if (IsZero(scale)) {
            scale = std::fabs(h[((k - 1) * n) + (k - 2)]);
            if (k + 1 <= n - 1) {
                scale += std::fabs(h[((k + 1) * n) + k]);
            }
        }
        if (sub > (XM_REAL_EPSILON * scale)) {
            continue; /* 相对量级不够小 ⇒ 不是分裂点 */
        }
        const double ab = (sub > std::fabs(h[((k - 1) * n) + k])) ? sub : std::fabs(h[((k - 1) * n) + k]);
        const double ba = (sub < std::fabs(h[((k - 1) * n) + k])) ? sub : std::fabs(h[((k - 1) * n) + k]);
        const double diff = std::fabs(h[((k - 1) * n) + (k - 1)] - h[(k * n) + k]);
        const double ad = std::fabs(h[(k * n) + k]);
        const double aa = (ad > diff) ? ad : diff;
        const double bb = (ad < diff) ? ad : diff;
        const double sTot = aa + ab;
        if (sTot <= 0.0) {
            return k; /* 对角元与非对角元全零 ⇒ 必然可拆 */        }
        if ((ba * (ab / sTot)) <=
            std::max(tiny, XM_REAL_EPSILON * (bb * (aa / sTot)))) {
            return k;
        }
    }
    return 0;
}

/// 从准三角（实 Schur）形式提取特征值
/// @param[in]  h   准三角矩阵（行主序，行距 n）
/// @param[in]  n   阶数
/// @param[out] re  特征值实部（长度 ≥ n）
/// @param[out] im  特征值虚部（长度 ≥ n）
/// @return 特征值个数（≤ n；复共轭对只计一个 ⇒ 少于 n）
/// @note **复共轭对只输出虚部 ≥ 0 的那一个**（另一半由共轭隐含；D-73 ⑥④）。
/// @note 2×2 块的判别式 `((a−d)/2)² + b·c`：> 0 ⇒ 两个实特征值；< 0 ⇒ 一对共轭
///       复特征值（实部 (a+d)/2、虚部 √(−判别式)）。
int64_t ExtractEigenvalues(const double* h, int64_t n, double* re, double* im)
{
    int64_t count = 0;
    int64_t i = 0;
    while (i < n) {
        if ((i == n - 1) || IsZero(h[((i + 1) * n) + i])) {
            /* 1×1 块：实特征值 */
            re[count] = h[(i * n) + i];
            im[count] = 0.0;
            ++count;
            ++i;
            continue;
        }
        const double a = h[(i * n) + i];
        const double b = h[(i * n) + (i + 1)];
        const double c = h[((i + 1) * n) + i];
        const double d = h[((i + 1) * n) + (i + 1)];
        const double half = 0.5 * (a + d);
        const double diff = 0.5 * (a - d);
        const double disc = (diff * diff) + (b * c);
        if (disc < 0.0) {
            /* 复共轭对：只输出虚部 ≥ 0 的那一个 */
            re[count] = half;
            im[count] = std::sqrt(-disc);
            ++count;
        } else {
            const double s = std::sqrt(disc);
            re[count] = half - s;
            im[count] = 0.0;
            ++count;
            re[count] = half + s;
            im[count] = 0.0;
            ++count;
        }
        i += 2;
    }
    return count;
}

/// 排序键比较：(实部, 虚部) 字典序；**不用浮点 ==**（22 篇：禁浮点 == 作逻辑判断）
/// @param[in] ar 待比较键的实部
/// @param[in] ai 待比较键的虚部
/// @param[in] br 参照键的实部
/// @param[in] bi 参照键的虚部
/// @return (ar, ai) 是否**严格小于** (br, bi)
bool KeyLess(double ar, double ai, double br, double bi)
{
    if (ar < br) {
        return true;
    }
    if (br < ar) {
        return false;
    }
    return (ai < bi);
}

/// 特征值排序：(实部升序, 虚部升序)；**稳定**插入排序 ⇒ 相同键的相对次序确定
/// @note 稳定性是位级可复现的要求之一（D-73 ⑥④ / 03 篇 §6）：重特征值之间若
///       次序不定，同一输入两次调用的输出顺序就会漂移。
void SortEigenvalues(double* re, double* im, int64_t count)
{
    for (int64_t i = 1; i < count; ++i) {
        const double kr = re[i];
        const double ki = im[i];
        int64_t j = i - 1;
        while ((j >= 0) && KeyLess(kr, ki, re[j], im[j])) {
            re[j + 1] = re[j];
            im[j + 1] = im[j];
            --j;
        }
        re[j + 1] = kr;
        im[j + 1] = ki;
    }
}
/// 全谱的最小间距（**诊断量**，不是误差界；03 篇 §3.4）
/// @param[in] re    特征值实部
/// @param[in] im    特征值虚部
/// @param[in] count 特征值个数
/// @return 任意两个不同特征值之间的最小距离；谱只有一个元素时为 +inf
/// @note 复共轭对的内部间距（λ 与 λ̄ 的距离 = 2·|Im|）**也计入** ⇒ 「一对几乎共轭
///       的复特征值」与「两个几乎重合的实特征值」都能被本诊断量捕捉到。
double MinPairGap(const double* re, const double* im, int64_t count)
{
    double best = std::numeric_limits<double>::infinity();
    for (int64_t i = 0; i < count; ++i) {
        if (im[i] > 0.0) {
            const double gap = 2.0 * im[i]; /* 共轭对的内部间距 */
            if (gap < best) {
                best = gap;
            }
        }
        for (int64_t j = i + 1; j < count; ++j) {
            const double gap = ScaledHypot(re[i] - re[j], im[i] - im[j]);
            if (gap < best) {
                best = gap;
            }
        }
    }
    return best;
}

} /* namespace */

namespace xm {
namespace linalg {

/// 迭代失败的**出口分类**：工作副本或累计变换已含非有限值 ⇒ `XM_NUMERIC`（数值失效，
/// 03 篇 §5.1）；否则 ⇒ `XM_CONVERGENCE`（迭代未收敛 / 超限中止）。
/// @param[in] h 上 Hessenberg 工作副本（n×n）
/// @param[in] q 累计变换（n×n）
/// @param[in] n 阶数
/// @return `XM_NUMERIC` 或 `XM_CONVERGENCE`（两者都**不写出参**）
/// @note **为什么在这里判**：与实对称路径（`Factor/Eigen.cpp` 的 `SymEigenImpl`）
///       **同口径** —— 那边是「先查有限性、再判未收敛」⇒ ⇒ 「产生了 NaN」与
///       「没收敛」两件事**按成因**分类，**不按撞上哪个出口**分类 ⇒ 否则同一个成因
///       会因迭代细节不同而报出不同的码（实测：极端量级输入下 NaN 会沿追赶路径的
///       「显式写零」产生假分裂，从而先撞上 `XM_CONVERGENCE` 出口 —— **偶然**得对，
///       不是**必然**得对）。
XmStatus NonConvergenceExit(const double* h, const double* q, int64_t n)
{
    if (!xm::linalg::AllFinite(h, n * n) || !xm::linalg::AllFinite(q, n * n)) {
        return XM_NUMERIC;
    }
    return XM_CONVERGENCE;
}

XmStatus NonsymEigenImpl(const XmMatrixView* a, void* work, XmLinalgNonsymResult* result,
                         int64_t maxStepsPerBlock, double* schurOut, double* transformOut)
{
    if (result == nullptr) {
        return XM_BAD_PARAM;
    }
    if (maxStepsPerBlock < 0) {
        maxStepsPerBlock = 0; /* 负预算视作 0 ⇒ 必然触发未收敛路径 */
    }
    const XmStatus pre = xm::linalg::PrecheckSquare(a, nullptr, XM_LINALG_MAX_DIM_F64);
    if (pre != XM_OK) {
        return pre;
    }
    const int64_t n = a->rows;
    if ((result->realParts == nullptr) || (result->imagParts == nullptr)) {
        return XM_BAD_PARAM;
    }
    if (OutputOverlapsInput(a, result->realParts) || OutputOverlapsInput(a, result->imagParts)) {
        /* 输入输出别名：结果未定义 ⇒ 拒绝（07 篇 §2.1 的别名规则） */
        return XM_BAD_PARAM;
    }

    /* 工作区：工作副本（n×n）+ 累计变换（n×n）+ 反射向量（n）+ 反射输入（n）
     *       + 平衡因子（n）+ 特征值实部（n）+ 特征值虚部（n） */
    const int64_t words = (2 * n * n) + (6 * n);
    Workspace ws;
    const XmStatus wsSt = ws.Init(work, words);
    if (wsSt != XM_OK) {
        return wsSt;
    }
    /* NOTE: **「工作区不足 ⇒ XM_BAD_PARAM」在 C ABI 层不可判定**（诚实登记，AGENTS.md
     *   §5「未落地的承诺原句入正文」）：`Workspace::Init` 在调用方给缓冲时把**容量**直接
     *   记成**请求量**（`m_capacityBytes = words * sizeof(double)`）⇒ `Capacity()` 恒
     *   等于请求量 ⇒ 「调用方缓冲真的不够」在运行时**无从得知**（C ABI 没有「缓冲真实
     *   大小」这个入参）⇒ ⇒ 本入口**不**声称能检出它；调用方的容量义务由公共头的
     *   @note（`2·n² + 6·n` 个 double）承担。
     *   ★ 此前此处有一条 `ws.Capacity() < words` 的检查 ⇒ **恒假（死代码）** ⇒ 已删除
     *     （留着它会让读代码的人以为该失败语义已被覆盖 ⇒ 违反「诚实登记」）。
     *   ⇒ D-73 ⑤ 的「工作区不足 ⇒ XM_BAD_PARAM」在本仓**不可达**（已登记为待裁项：
     *     要让它可达，须改公共签名（加显式容量入参）⇒ 属跨层契约变更，不在本波范围）。 */
    double* h = ws.Alloc(n * n);
    double* q = ws.Alloc(n * n);
    double* v = ws.Alloc(n);
    double* w = ws.Alloc(n);
    double* bal = ws.Alloc(n);
    double* re = ws.Alloc(n);
    double* im = ws.Alloc(n);
    if ((h == nullptr) || (q == nullptr) || (v == nullptr) || (w == nullptr) ||
        (bal == nullptr) || (re == nullptr) || (im == nullptr)) {
        return XM_OOM;
    }

    /* 工作副本：按行优先、列序递增的固定顺序拷贝（03 篇 §6.2 的归约顺序纪律） */
    xm::linalg::Dense src;
    src.data = h;
    src.rows = n;
    src.cols = n;
    const XmStatus cp = xm::linalg::CopyViewToDense(a, src);
    if (cp != XM_OK) {
        return cp;
    }

    /* ‖A‖_inf：**原矩阵**的无穷范数（平衡只影响计算路径，不影响误差口径的参照量） */
    const double normA = xm::linalg::NormInf(h, n, n);

    /* ① 平衡（Parlett–Reinsch，缩放因子取 2 的幂） */
    for (int64_t i = 0; i < n; ++i) {
        bal[i] = 1.0;
    }
    BalanceMatrix(h, n, bal);

    /* ② 上 Hessenberg 化（Householder 相似变换，累积 U） */
    HessenbergReduce(h, q, n, v, w);

    /* ③ Francis 双移位隐式 QR 迭代 ⇒ 准三角 T（累积 V）
     *    结构：自底向上逐块收敛 —— 活动块 [l, m] 的右端 m 固定，先在块内反复做双移位步，
     *    直到块的左端 l 处出现「可忽略」的次对角元 ⇒ 该 1×1 / 2×2 块已收敛 ⇒ 令 m = l−1
     *    继续处理更上面的块（已收敛的下部区域**不再被扰动**）。 */
    const double tiny = SplitFloor(n);
    int64_t m = n - 1;
    int64_t sinceDeflation = 0;
    while (m >= 0) {
        int64_t l = 0;
        bool blockDone = false;
        for (int64_t step = 0; step <= maxStepsPerBlock; ++step) {
            /* 找活动块左端：自底向上找第一个「可忽略」的次对角元 */
            l = FindSplitIndex(h, n, m, tiny);
            if (l > 0) {
                h[(l * n) + (l - 1)] = 0.0; /* 显式写零 ⇒ 块与上部彻底解耦 */
            }
            if (l >= m - 1) {
                blockDone = true; /* 1×1（l == m）或 2×2（l == m−1）块已收敛 */
                break;
            }
            ++sinceDeflation;
            /* 移位来源：尾 2×2 的特征值；停滞期（每 kNonsymExceptionalEvery 步）改用异常移位 */
            ShiftPoly poly;
            const int mode = ((sinceDeflation % kNonsymExceptionalEvery) == 0) ? 1 : 0;
            bool shiftOk = ComputeShiftPoly(h, n, m, mode, poly);
            if (!shiftOk) {
                shiftOk = ComputeShiftPoly(h, n, m, 1, poly);
            }
            if (!shiftOk) {
                /* 移位完全退化 ⇒ 判未收敛（不写任何字段） */
                return NonConvergenceExit(h, q, n);
            }
            if (!FrancisStep(h, q, n, l, m, poly, v, w)) {
                /* 双移位向量退化 ⇒ 换异常移位再试一次 */
                ShiftPoly polyExc;
                if (!ComputeShiftPoly(h, n, m, 1, polyExc) ||
                    !FrancisStep(h, q, n, l, m, polyExc, v, w)) {
                    return NonConvergenceExit(h, q, n);
                }
            }
        }
        if (!blockDone) {
            /* 迭代预算耗尽 ⇒ 判未收敛（**绝不**当作已收敛，03 篇 §5.1.1） */
            return NonConvergenceExit(h, q, n);
        }
        m = l - 1;
        sinceDeflation = 0;
    }

    if (!xm::linalg::AllFinite(h, n * n) || !xm::linalg::AllFinite(q, n * n)) {
        /* 运算中产生 NaN / ±Inf ⇒ 数值失效（03 篇 §5.1） */
        return XM_NUMERIC;
    }

    /* 特征值提取 + 排序（(实部升序, 虚部升序)） */
    const int64_t count = ExtractEigenvalues(h, n, re, im);
    if (!xm::linalg::AllFinite(re, count) || !xm::linalg::AllFinite(im, count)) {
        return XM_NUMERIC;
    }
    SortEigenvalues(re, im, count);

    /* 后向尺度误差界：δ = c·eps·n·‖A‖_inf（c = 64、f(n) = n；‖A‖_inf 取原矩阵）
     * ★ **零值分支**：`‖A‖_inf = 0` ⇒ `A = 0` ⇒ 全部特征值为 0 ⇒ `err = {0, 0}`
     *   （D-73 ③ 明确允许「真值范数为零时两者取 0」）⇒ ⇒ 按 03 篇 §3.1「两者皆 0 表示
     *   『精确』」+「**上界为 0 ⇒ 必须 EXACT**」⇒ 此时 `cert = XM_CERT_EXACT`
     *   （**不能**用「把 rel 取非零」来规避：`|value| = 0` ⇒ `rel·|value| ≡ 0` ⇒ 有效
     *   上界不变，且与「两者皆 0 表示精确」的表达不符）。 */
    double delta = 0.0;
    double rel = 0.0;
    const bool zeroSpectrum = IsZero(normA);
    if (!zeroSpectrum) {
        delta = kNonsymBoundC * XM_REAL_EPSILON * static_cast<double>(n) * normA;
        rel = delta / normA;
    }

    /* 谱间距诊断量与病态迹象标志（**独立字段**，不塞进 cert；D-73 ④） */
    const double gap = MinPairGap(re, im, count);
    const uint8_t suspect = (gap <= delta) ? 1u : 0u;

    /* 白盒出口：Schur 形式 T 与相似变换 Q = D·(U·V) */
    if (schurOut != nullptr) {
        for (int64_t i = 0; i < n * n; ++i) {
            schurOut[i] = h[i];
        }
    }
    if (transformOut != nullptr) {
        for (int64_t i = 0; i < n; ++i) {
            for (int64_t j = 0; j < n; ++j) {
                transformOut[(i * n) + j] = bal[i] * q[(i * n) + j];
            }
        }
    }

    /* ── 提交（全部结果就绪后一次性写入，07 篇 §5 的事务性） ── */
    for (int64_t i = 0; i < count; ++i) {
        result->realParts[i] = re[i];
        result->imagParts[i] = im[i];
    }
    result->valueCount = count;
    result->err.abs = delta;
    result->err.rel = rel;
    /* ★ cert 档位：零值分支 ⇒ EXACT（03 篇 §3.1：上界为 0 ⇒ 必须 EXACT）；
     *   其余（`err` 非零）⇒ BOUNDED（D-73 ④）。**未收敛分支不受影响**（那条路
     *   在更早就 `return XM_CONVERGENCE` ⇒ 一个字段都不写）。 */
    result->cert = zeroSpectrum ? XM_CERT_EXACT : XM_CERT_BOUNDED;
    result->minPairGap = gap;
    result->defectiveSuspect = suspect;
    for (int64_t i = 0; i < 7; ++i) {
        result->reserved[i] = 0;
    }
    return XM_OK;
}

} /* namespace linalg */
} /* namespace xm */

XmStatus XmLinalg_NonsymEigen(const XmMatrixView* a, void* work, XmLinalgNonsymResult* result)
{
    /* 公共入口 = 层内私有实现 + 层内默认迭代预算（预算不进公共面，D-71 一致） */
    return xm::linalg::NonsymEigenImpl(a, work, result, kNonsymMaxStepsPerBlock, nullptr,
                                        nullptr);
}
