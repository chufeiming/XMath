/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   BigRealMpfr.hpp
 *  模块:   arith（L0 精确与任意精度算术） / internal（多精度实数的 MPFR 后端契约）
 *  职责:   XmBigReal 在 MPFR 构型下的后端原语声明（算术 / 比较 / 转换）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 后端只在 `XM_HAVE_MPFR` 构型下存在**：本头被 `BigReal.cpp` 与
 *      `Convert.cpp` 以条件包含的方式引用 ⇒ 缺后端构型（`XM_HAVE_MPFR=0`）
 *      下本头**不声明任何符号**，既有「帧 + 舍入内核」的 53 位回退路径**逐字未动**
 *      （04 篇 §4.3 纪律 5：缺后端只允许改变性能与误差界，不允许改变语义）。
 *
 *      **R2 公共 ABI 零漂移**：本头是**私有头**（src 树内），只被本层实现引用；
 *      公共面 `XmBigReal` 仍是不透明句柄 ⇒ 公共签名与布局**一字未改**（23 篇 §5）。
 *
 *      **R3 舍入模式的映射不是一一对应**：本层的 `XmRnd` 有五个值，MPFR 的基本
 *      舍入模式只有四种（就近 / 向零 / 向 +∞ / 向 -∞）⇒ 「远离零」由**两次定向
 *      舍入组合**实现（见 `BigRealMpfr.cpp` 的盒式头 R4）⇒ **不得**假装等价。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、arith/internal/types
 *  导出:   xm::arith 命名空间内的 MPFR 后端原语
 *  不变量: 本头声明的函数**只在 `XM_HAVE_MPFR=1` 时存在**；失败路径不写
 *          调用方出参；产出的 Rep 尾数缓冲由调用方释放
 *  线程:   confined（函数本身无状态；写入的 Rep 由调用方独占）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-11-15  rev1  初版（W-R12-BIGNUM：XmBigReal 的 MPFR 后端契约）
 *============================================================================*/
#ifndef XMATH_ARITH_INTERNAL_BIGREALMPFR_H
#define XMATH_ARITH_INTERNAL_BIGREALMPFR_H

#include <stdint.h>

#include "XMath/Core/Status.h"

#include "Arith/Internal/Types.hpp"

#if XM_HAVE_MPFR

namespace xm {
namespace arith {

/// MPFR 后端的二元运算种类
enum XmI_MpfrOp {
    XM_I_MPFR_ADD = 0, ///< 加法
    XM_I_MPFR_SUB = 1, ///< 减法
    XM_I_MPFR_MUL = 2, ///< 乘法
    XM_I_MPFR_DIV = 3  ///< 除法
};

/// MPFR 后端的运算产出（Rep + 舍入信息）
/// @note 尾数缓冲由调用方释放（与既有 `XmI_BigRealMakeRep` 的所有权口径一致）。
struct XmI_MpfrResult {
    XmBigRealRep rep;  ///< 结果（符号 + 精度 + 指数 + 尾数 + 模式）
    bool exact;        ///< 本次计算**未发生任何舍入**（⇒ 结果可判定为精确）
    double absBound;   ///< 有限绝对误差上界（exact 时恒为 0；退化档由调用方改写）
};

/// 二元运算（结果精度 = prec；按 rnd 舍入；误差界为「单次舍入」上界）
/// @param[in]  op  运算种类
/// @param[in]  a   左操作数（Rep）
/// @param[in]  b   右操作数（Rep）
/// @param[in]  prec 结果精度（位，≥ 2）
/// @param[in]  rnd  舍入模式（XM_RND_* 之一）
/// @param[out] out  产出（失败时不写）
/// @return XM_OK 成功。
/// @retval XM_BAD_PARAM 出参为空或 prec < 2。
/// @retval XM_DOMAIN    除数为零（值域外）。
/// @retval XM_OOM       尾数分配失败。
XmStatus XmI_MpfrBinary(XmI_MpfrOp op, const XmBigRealRep* a, const XmBigRealRep* b,
                         int32_t prec, int32_t rnd, XmI_MpfrResult* out);

/// 重新舍入到目标精度（SetPrec / SetPrecExact 的计算内核）
/// @param[in]  a    源值（Rep）
/// @param[in]  prec 目标精度（位，≥ 2）
/// @param[in]  rnd  舍入模式（XM_RND_* 之一）
/// @param[out] out  产出（失败时不写）
/// @return XM_OK 成功；XM_BAD_PARAM 出参为空或 prec < 2；XM_OOM 尾数分配失败。
XmStatus XmI_MpfrReround(const XmBigRealRep* a, int32_t prec, int32_t rnd,
                          XmI_MpfrResult* out);

/// 精确比较（按数学值；精度不同的两个操作数也可比较）
/// @param[in] a 左操作数（Rep）
/// @param[in] b 右操作数（Rep）
/// @return -1（a < b）/ 0（a == b）/ +1（a > b）
int32_t XmI_MpfrCmp(const XmBigRealRep* a, const XmBigRealRep* b);

/// 由 double 装载（按目标精度与模式舍入）
/// @note double 的有效位 ≤ 53 ⇒ 目标精度 ≥ 53 时**恒精确**；次正规 double 在
///       MPFR 侧被**精确表示**（MPFR 无次正规数，但本层的指数域无下溢 ⇒ 无差异）。
XmStatus XmI_MpfrFromDouble(double x, int32_t prec, int32_t rnd, XmI_MpfrResult* out);

/// 由整数幅值装载（BigInt / 定标数 → BigReal）
/// @param[in]  mag  整数幅值（Rep；**符号由本函数按 `mag->sign` 承担**）
/// @param[in]  exp2 二进制指数（值 = 幅值 × 2^exp2；定标数的 `2^-fracBits` 走这里）
XmStatus XmI_MpfrFromMag(const XmBigIntRep* mag, int64_t exp2, int32_t prec, int32_t rnd,
                          XmI_MpfrResult* out);

/// 由有理数装载（分子幅值 / 分母幅值 → BigReal）
/// @param[in] num 分子幅值（Rep）
/// @param[in] den 分母幅值（Rep；恒 > 0）
XmStatus XmI_MpfrFromRatio(const XmBigIntRep* num, const XmBigIntRep* den, int32_t prec,
                            int32_t rnd, XmI_MpfrResult* out);

/// 取整到整数（按模式；输出整数幅值）
/// @param[in]  a      源值（Rep）
/// @param[in]  exp2   二进制指数（先缩放：值 × 2^exp2，**再**取整）
/// @param[in]  rnd    舍入模式（XM_RND_* 之一）
/// @param[out] outMag 整数幅值（新分配的 Rep；调用方负责释放）
/// @param[out] exact  原值**本来就是整数**（⇒ 未发生任何舍入）
/// @return XM_OK 成功；XM_BAD_PARAM 出参为空；XM_UNSUPPORTED 幅值超出整数能力边界。
XmStatus XmI_MpfrToIntMag(const XmBigRealRep* a, int64_t exp2, int32_t rnd,
                          XmBigIntRep* outMag, bool* exact);

} /* namespace arith */
} /* namespace xm */

#endif /* XM_HAVE_MPFR */

#endif /* XMATH_ARITH_INTERNAL_BIGREALMPFR_H */
