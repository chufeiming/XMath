/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   ChebyshevNodes.cpp
 *  模块:   numeric（L6 数值方法） / cheb（Chebyshev 节点生成器）
 *  职责:   Chebyshev 节点/权生成与 Clenshaw 求值器的对外实现（全库唯一一份）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 生成器是 L7 的下游依赖，签名必须稳**：10 篇 §2.6 裁定 Clenshaw–Curtis
 *      求积与 Chebyshev 逼近**共用同一套节点/权/求值器**，生成器落在 L6、
 *      L7 向下调用 ⇒ 全库只有一份实现（00 篇 §3.2「同一件事只写一遍」）。
 *      本文件是该唯一实现的落点。
 *
 *      **R2 节点的误差界只含「表示误差」**：节点由 QL 特征分解生成，其误差是
 *      特征值计算的舍入（E1，量级 ~n·u）⇒ `err` 给这一项。它**不是**「用这组
 *      节点做求积的误差界」——后者由求积族自己组装（10 篇 §4.2）。
 *
 *      **R3 失败不写出参**：任一失败路径上 `x` / `w` / `value` / `err` 一律
 *      **不被写入**（22 篇 §3.1）；调用方可用哨兵值区分「没算」与「算了是 0」。
 *------------------------------------------------------------------------------
 *  依赖:   numeric/chebyshev、numeric/internal/XmI_Numeric.h
 *  导出:   XmNumeric_ChebyshevNodesLobatto、XmNumeric_ChebyshevNodesGauss、
 *          XmNumeric_ChebyshevClenshaw
 *  不变量: 节点生成成功时 x 严格升序且落在 [−1, 1] 内；Gauss 型的权全为正；
 *          err.abs 恒为有限非负值
 *  线程:   immutable（纯函数，无共享可变状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W6-O601：L6 数值方法层首批落地）
 *      2026-10-23  rev2  W18（D-45 ①「有界分配」）：两个节点生成入口加**节点数
 *                      上界 1024** 的判红（越界在分配之前 ⇒ 分配失败被限制在**有界的小额申请**上）
 *      2026-10-23  rev3  W18（裁定二 / 三）：上界判红改**直接引用公共宏**
 *                      XM_NUMERIC_MAX_NODES（唯一公共定义点 numeric/chebyshev）⇒ 只留
 *                      一份数字；并按裁定二订正「分配失败不可达」措辞（① **不承诺**
 *                      字面返回 XM_OOM）；`GammaK` 的倍数改在**实数**上算（免整型溢出 UB）
 *============================================================================*/

#include "XMath/Numeric/Chebyshev.h"


#include <cstdint>
#include <vector>
#include "../Internal/XmI_Numeric.h"

namespace {

using xm::numeric::ChebyshevNodesGauss;
using xm::numeric::ChebyshevNodesLobatto;
using xm::numeric::ClenshawEval;
using xm::numeric::GammaK;

/// 节点/权生成的 E1 表示误差上界（特征值计算的舍入累积）
double NodeGenErr(int64_t n)
{
    return GammaK((4.0 * static_cast<double>(n)) + 4.0);
}

} /* namespace */

XmStatus XmNumeric_ChebyshevNodesLobatto(int32_t n, double* x, XmErrBound* err)
{
    if ((x == nullptr) || (err == nullptr) || (n < 2)) {
        return XM_BAD_PARAM;
    }
    /* 上界 XM_NUMERIC_MAX_NODES（D-45 ①「有界分配」）：节点数越界在**分配之前**
     * 就被判红 ⇒ 内部工作区的分配量有可证上界 ⇒ 分配失败被限制在有界的小额申请上
     * （25 篇 §3）。 */
    if (static_cast<int64_t>(n) > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }
    const int64_t nn = static_cast<int64_t>(n);
    if (!ChebyshevNodesLobatto(nn, x)) {
        return XM_NUMERIC;
    }
    err->abs = NodeGenErr(nn);
    err->rel = 0.0;
    return XM_OK;
}

XmStatus XmNumeric_ChebyshevNodesGauss(int32_t n, double* x, double* w, XmErrBound* err)
{
    if ((x == nullptr) || (w == nullptr) || (err == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    /* 上界 XM_NUMERIC_MAX_NODES（D-45 ①「有界分配」）：特征向量工作区是 O(n²)
     * （n = XM_NUMERIC_MAX_NODES 时约
     * 8 MiB）⇒ 越界在**分配之前**就被判红 ⇒ 分配失败被限制在**有界的小额申请**上（25 篇 §3）。 */
    if (static_cast<int64_t>(n) > XM_NUMERIC_MAX_NODES) {
        return XM_BAD_PARAM;
    }
    const int64_t nn = static_cast<int64_t>(n);
    std::vector<double> xs(static_cast<size_t>(nn));
    std::vector<double> ws(static_cast<size_t>(nn));
    if (!ChebyshevNodesGauss(nn, xs.data(), ws.data())) {
        return XM_NUMERIC;
    }
    for (int64_t i = 0; i < nn; ++i) {
        x[i] = xs[static_cast<size_t>(i)];
        w[i] = ws[static_cast<size_t>(i)];
    }
    err->abs = NodeGenErr(nn);
    err->rel = 0.0;
    return XM_OK;
}

XmStatus XmNumeric_ChebyshevClenshaw(int32_t n, const double* c, double x, double* value,
                                      XmErrBound* err)
{
    if ((c == nullptr) || (value == nullptr) || (err == nullptr) || (n < 1)) {
        return XM_BAD_PARAM;
    }
    const int64_t nn = static_cast<int64_t>(n);
    double sum = 0.0;
    for (int64_t j = 0; j < nn; ++j) {
        sum += std::fabs(c[j]);
    }
    double v = 0.0;
    ClenshawEval(nn, c, x, &v);
    if (!Xm_IsFinite(v)) {
        return XM_NUMERIC;
    }
    *value = v;
    /* E1：递推求值本身的舍入（n 次乘加 ⇒ γ_n·Σ|c_j|） */
    err->abs = GammaK(static_cast<double>(nn)) * sum;
    err->rel = 0.0;
    return XM_OK;
}
