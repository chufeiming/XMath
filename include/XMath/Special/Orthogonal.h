/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Orthogonal.h
 *  模块:   special（L7 特殊函数） / orthogonal（正交多项式族）
 *  职责:   六族正交多项式（Legendre / Chebyshev / Jacobi / Hermite /
 *          Gegenbauer / Laguerre）的统一求值入口
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **六族用"族枚举 + 参数数组"而不是 6×3 = 18 个独立函数**（11 篇 §2.4）：
 *      各族的参数个数与含义不同（Jacobi 传 2 个、Gegenbauer 传 1 个、其余 0 个）
 *      ⇒ 用 `params` 承载，ABI 条目从 18 降到 1 ⇒ 避开 00 篇 §6.2 的 ABI 膨胀。
 *      **参数个数与含义逐族写死在本头**（调用方按族传参，库不猜）。
 *
 *      **求值按"解的性质"分两条路径**（11 篇 §4.7 字面写"六族都用 Clenshaw 三步
 *      递推"，此处**技术性修正**，理由见下）：三项递推有**极大解**与**极小解**两个
 *      方向，后向（Clenshaw）递推**只对极小解稳定**。
 *      · **振荡区**（Legendre / Chebyshev / Jacobi / Gegenbauer 的 |x| <= 1；
 *        Hermite 的 |x| <= √(2n)；Laguerre 的 x ∈ [0, 4n+2]）：多项式是**极小解**
 *        （有界振荡）⇒ 走 **Clenshaw 后向递推**。
 *      · **极大解区**（其余点）：多项式是**极大解**（指数增长）⇒ Clenshaw 后向递推
 *        对应**退化解**（指数级病态）⇒ 走**前向递推**。
 *      递推系数由各族的解析公式给出，系数本身的舍入**计入误差界**。
 *
 *      **实测口径**（21 篇 §3.1 的 tolSrc 要求）：n <= 500、|x| ∈ [0.1, 0.9] 的网格
 *      上，"朴素 double 前向三项递推"与"本库 Clenshaw"的相对误差**同量级**（实测
 *      n = 500 时都在 1e-14 量级）⇒ 切换的依据**不是**"前向递推误差按 n²u 增长"，
 *      而是**极大解区后向递推本身退化**。
 *
 *      **大 n 的溢出用缩放表示处理**（11 篇 §4.7）：Hermite / Laguerre 在大 n、
 *      大 x 时指数增长 ⇒ 内部以"尾数 + 二进制指数"表示中间量，**不依赖任何单一
 *      double 的量程**；只有最终结果超出 f64 范围时才返回 XM_NUMERIC。
 *
 *      **f32 与 f64 两档同源**（03 篇 §8 范式 6）：两档由**同一份模板实例化**
 *      产生，切换点与定义域判定逐条同构；内部一律用 double 递推，最终**单次**
 *      舍入到目标档。`long double` 档按 Q-04 暂不公开为独立 ABI 入口。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmErrBound）、core/status（XmStatus）
 *  导出:   XmOrthoFamily、XmSpecial_OrthoEval、XmSpecial_OrthoEvalF
 *  不变量: ① err 为空指针 ⇒ 返回 XM_BAD_PARAM 且不写 value；
 *          ② 失败路径不写 value 与 err（22 篇 §3.1）；
 *          ③ NaN 入参 ⇒ XM_BAD_PARAM；定义域外 ⇒ XM_DOMAIN；
 *          ④ 同输入两次调用的结果逐位相同（03 篇 §6）
 *  线程:   immutable（纯函数，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-21  rev1  初版（W7-O701：L7 特殊函数第一批 —— 正交多项式族）
 *============================================================================*/
#ifndef XMATH_SPECIAL_ORTHOGONAL_H
#define XMATH_SPECIAL_ORTHOGONAL_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 正交多项式族（11 篇 §2.4 的族枚举）[STABLE]
typedef enum XmOrthoFamily {
    XM_ORTHO_LEGENDRE = 0,    ///< Legendre P_n(x)
    XM_ORTHO_CHEBYSHEV = 1,   ///< Chebyshev T_n(x)（第一类）
    XM_ORTHO_JACOBI = 2,      ///< Jacobi P_n^(α,β)(x)
    XM_ORTHO_HERMITE = 3,     ///< Hermite H_n(x)（**物理学家**定义，H_1 = 2x）
    XM_ORTHO_GEGENBAUER = 4,  ///< Gegenbauer C_n^λ(x)
    XM_ORTHO_LAGUERRE = 5     ///< Laguerre L_n(x)（α = 0 的标准型）
} XmOrthoFamily;

/**
 * @brief 正交多项式求值（Clenshaw 三步递推）。[STABLE]
 * @param[in] family 族（XmOrthoFamily 之一；取值越界 ⇒ XM_BAD_PARAM）
 * @param[in] n      阶数（n >= 0；n = 0 时结果为 1）
 * @param[in] params 族参数指针；**参数个数逐族写死**：
 *                    Legendre / Chebyshev / Hermite / Laguerre 不需要参数（可传 NULL）；
 *                    Jacobi 传 2 个（α, β，按此顺序），Gegenbauer 传 1 个（λ）；
 *                    Jacobi / Gegenbauer 传 NULL ⇒ XM_BAD_PARAM
 * @param[in]  x     求值点
 * @param[out] value 多项式值；失败时不写
 * @param[out] err   误差上界；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，n < 0，family 越界，或该族需要参数
 *                       而 params 为空；x 为 NaN。
 * @retval XM_DOMAIN     Jacobi 的 α 或 β <= −1；Gegenbauer 的 λ <= 0（族在该参数下
 *                       退化或非正交 ⇒ 不给结果）。
 * @retval XM_NUMERIC   结果超出 f64 范围（Hermite / Laguerre 在大 n、大 x 时指数增长）。
 * @note 误差界：振荡区（Clenshaw 路径）为
 *       |真值 − 值| <= 8·n·u·(工作区最大量级) + 8·u·|值| + 0.5·ulp(值)；极大解区
 *       （前向递推路径）的舍入累积按 n²u 计 ⇒ 界相应放宽。相对项 `err.rel` 同步
 *       给出（= err.abs / |value|）——**按 D-22 裁定，调用方判定"误差是否落在界内"
 *       时须取宽松者 `max(err.abs, err.rel·|value|)`，不得只读 `err.abs`**。
 * @note 内部以"尾数 + 二进制指数"表示中间量 ⇒ 大 n 不会因中间量溢出而失效。
 * @warning 溢出与定义域外时**不写** value 与 err（22 篇 §3.1）。
 * @see XmOrthoFamily
 */
XmStatus XmSpecial_OrthoEval(uint8_t family, int32_t n, const double* params, double x,
                              double* value, XmErrBound* err);

/**
 * @brief 正交多项式求值（f32 档，与 f64 档同一模板实例化）。[STABLE]
 * @param[in] family 族（XmOrthoFamily 之一；取值越界 ⇒ XM_BAD_PARAM）
 * @param[in] n      阶数（n >= 0）
 * @param[in] params 族参数指针（f32 口径；参数个数逐族写死，同 f64 档）
 * @param[in]  x     求值点（f32）
 * @param[out] value 多项式值（f32）；失败时不写
 * @param[out] err   误差上界（**f64 口径**）；成功时恒被写入，失败时不写
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK        求值成功。
 * @retval XM_BAD_PARAM value / err 为空指针，n < 0，family 越界，params 缺失，或 x 为 NaN。
 * @retval XM_DOMAIN     Jacobi 的 α 或 β <= −1；Gegenbauer 的 λ <= 0。
 * @retval XM_NUMERIC   结果超出 f32 范围。
 * @note 内部一律用 double 递推，最终**单次**舍入到 f32 ⇒ 不引入双重舍入。
 * @see XmSpecial_OrthoEval
 */
XmStatus XmSpecial_OrthoEvalF(uint8_t family, int32_t n, const float* params, float x, float* value,
                               XmErrBound* err);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_SPECIAL_ORTHOGONAL_H */
