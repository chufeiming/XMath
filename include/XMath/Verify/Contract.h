/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Contract.h
 *  模块:   verify（横切-V 可验证计算） / contract（层内公共契约类型）
 *  职责:   XmSign（符号四态）与 XmCertResult（可判定性 + 误差界的联合出参容器）
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **判定结果必须"要么全写、要么全不写"**（16 篇 §5.1 第 2 条）：本层的每个
 *      运算都要同时给出「可判定性四态」与「误差上界」两样东西。若允许调用方看到
 *      "cert 已更新、err 还是上一次的旧值"的半状态，它就无法判断手里的界是不是
 *      这次结果的界 ⇒ 半状态比没有状态更危险（它会让人拿旧界去信新值）。
 *
 *      **`XmCert` 描述的是"那一个被判定的东西"，不是"整个函数的可信度"**
 *      （03 篇 §4）：本层里被判定的东西是**符号**（球/区间跨不跨零）与**包围的
 *      有效性**（界是不是真的装住了真值）。因此同一个 `XmCertResult` 里，
 *      `cert` 说的是"符号能不能定"，`err` 说的是"包围有多宽"——两者**不是同一
 *      个量**，头注释必须写明（本头已写）。
 *
 *      **`INCONCLUSIVE` 不得被悄悄吞掉**（03 篇 §4.1）：跨零时必须显式返回
 *      `XM_CERT_INCONCLUSIVE` + `XM_SIGN_ANY`，**禁止**用球心符号冒充真值符号。
 *      这是球算术最常见的误用，也是本层把 `sign` 做成独立枚举（而不是复用
 *      `XmCert`）的原因：调用方必须显式处理"符号不可判定"这一支。
 *
 *      **「退化」必须可观测**（28 篇 D-107 的落地，2026-10-25）：本层的退化路径
 *      （三角包络退回平凡界 `[-1, 1]`、分裂点归属不可判定时的保守并入）**返回的
 *      仍然是 XM_OK**，且**结果仍然包含真值**（不会给错值）⇒ ⇒ 若不给标志，调用方
 *      **无法区分「真包络」与「兜底出来的宽区间」** ⇒ ⇒ 本结构体用 `degraded`
 *      字节把这件事**公开**出来 ⇒ 退化路径置 1，其余路径置 0。
 *------------------------------------------------------------------------------
 *  依赖:   core/precision（XmCert / XmErrBound）、core/status（XmStatus）
 *  导出:   XmSign、XmSign 的四个枚举值、XmCertResult
 *  不变量: ① cert == XM_CERT_INCONCLUSIVE ⇒ sign == XM_SIGN_ANY；
 *          ② empty == 1 ⇒ 本次调用**没有**产出可用结果（容器保持调用方原值）；
 *          ③ cert == XM_CERT_EXACT ⇒ err 为 {0, 0}（判定精确 ⇒ 无误差）；
 *          ④ reserved / reserved2 恒为 0；degraded ∈ {0, 1} 且**恒由库写入**
 *  线程:   immutable（纯类型，无状态）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *      2026-10-25  rev2  **原 3 字节保留区拆出 1 字节 ⇒ 新增 `degraded`**（28 篇
 *                   D-107：「本次结果是否走了兜底（退化）路径」的公共可观测标志）。
 *                   事由 = D-102 收紧三角包络后留下的残留缺口：**退化路径与「本来
 *                   就很宽的区间」在公共输出上不可区分** ⇒ 调用方无法分辨「算得紧」
 *                   与「退了兜底」。**载体裁定** = 从**原 3 字节保留区**里拆 1 字节
 *                   （`reserved` 缩为 **2 字节**）⇒ **不新增字段、不新增枚举值、
 *                   不新增函数参数** ⇒ ★ **`sizeof` 不变，且除 `reserved` 外所有
 *                   字段的 offset 逐字不变**（`reserved` 自身由 offset 15 移到 16、
 *                   字节数 3 → 2 ⇒ **它占用的字节区间不变**；改前实测：
 *                   `sizeof`=40、`err`@24、`workBits`@18、`reserved2`@20）
 *                   ⇒ ⇒ 唯一的**公开面**变化是**字段名**（offset 15 上
 *                   `reserved` ⇒ `degraded`）⇒ **ABI 基线须由负责人重生成**
 *                   （`docs/ABI` 下的基线文件是负责人的路权 ⇒ 本波不改）。
 *      2026-10-25  rev3  **措辞订正（只改注释 ⇒ ABI 零漂移）**（W-N7b-fix 的 ①②）：
 *                   ① **去掉会被读成数组下标的「保留区 + 下标」记法**（C 记法下字面
 *                      读作「第 N 个元素」⇒ 调用方照字面做会**越界写**到紧邻的
 *                      `workBits` 低字节 ⇒ 本版一律改用**字节数**表述）；
 *                   ② **布局承诺按实测改写**（rev2 的「所有字段 offset 逐字不变」
 *                      字面**不成立** ⇒ 改为「除 `reserved` 外逐字不变」，与 16 篇
 *                      §7.11 的实测表逐字对齐）。
 *                   ★ **签名 / 稳定级 / 结构体布局 / 枚举集合一字未改** ⇒ 7 条布局
 *                      冻结断言仍全部通过 ⇒ **ABI 零漂移**。
 *============================================================================*/
#ifndef XMATH_VERIFY_CONTRACT_H
#define XMATH_VERIFY_CONTRACT_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 符号结论（16 篇 §2.1）
/// @note **XM_SIGN_ANY 不是"任意符号"而是"符号不可判定"**：球/区间跨零时必须
///       返回它，调用方**不得**改用球心符号代替（16 篇 §4.2 的纪律）
typedef enum XmSign {
    XM_SIGN_NEG  = -1,  ///< 真值严格为负
    XM_SIGN_ZERO = 0,   ///< 真值精确为零
    XM_SIGN_POS  = 1,   ///< 真值严格为正
    XM_SIGN_ANY  = 2    ///< 符号不可判定（球/区间跨零，或定义域外）
} XmSign;

/// 运算/判定结果的联合出参容器（可判定性 + 误差界）
/// @note **与 16 篇 §2.2 的提案同布局、同 sizeof（40 字节）**：本版把提案中的
///       **6 字节保留区**拆成 `empty` + **2 字节保留区**（字段名 `reserved`）+
///       `degraded` + `workBits` + `reserved2` ⇒ 既有二进制布局不受影响
///       （23 篇 §4「只追加不修改」）。
/// @note `cert` 判定的是**符号**能否被确定；`err` 描述的是**包围/结果的误差上界**
///       （两者不是同一个量，见盒式头说明）。
/// @note ★ **`degraded` = 「本次结果是否走了兜底（退化）路径」的公共标志**
///       （28 篇 D-107）：`degraded == 1` ⇒ 本次结果**由兜底/退化路径产出**
///       （平凡界 `[-1, 1]`；或归属不可判定时的保守并入）⇒ ⇒ **结果仍然包含真值**
///       （不会给错值），但**不携带真包络信息** ⇒ 调用方据此判断「结果可信但很宽」。
///       `degraded == 0` ⇒ 本次结果是**真包络**路径产出。
/// @note ★ **调用方必须把 `reserved`（**2 字节**的保留区）与 `reserved2` 置 0**；
///       **`degraded` 由库写**（调用方**不得**依赖它的初值，也**不得**在调用后
///       自行改写它）。
/// @note ★ **本头不使用「保留区 + 下标」这种记法**：C 的数组记法下「`reserved`
///       加下标 2」字面读作「第 3 个元素」，而本结构的 `reserved` **只有 2 个元素**
///       ⇒ 照字面做会**越界写**到紧邻的 `workBits` 低字节 ⇒ ★ **故本头一律用
///       字节数表述**（「`reserved`（2 字节）」）⇒ **调用方照本注释做不会越界**。
typedef struct XmCertResult {
    uint32_t  structSize;   ///< 调用方必须填 sizeof(XmCertResult)；不匹配判 XM_BAD_PARAM
    XmCert    cert;         ///< 可判定性（03 篇 §4 四态）
    XmSign    sign;         ///< 符号结论；cert == XM_CERT_INCONCLUSIVE 时恒为 XM_SIGN_ANY
    uint8_t   certified;    ///< 1 = err 是**可证界**（经认证路径产出）；0 = 启发式声明界
    uint8_t   hasCert;      ///< 1 = 本结果附带可复核的证书对象（XmVerify_Certificate*）
    uint8_t   empty;        ///< 1 = 本次**未产出可用结果**（定义域外 / 无界 / 不可判定）
    uint8_t   degraded;     ///< 1 = 本次结果**由兜底/退化路径产出**（结果仍含真值，但不携带真包络信息）；0 = 真包络路径产出
    uint8_t   reserved[2];  ///< 保留；必须置 0
    uint16_t  workBits;     ///< 认证路径实际使用的工作精度（位）；0 = 未进入认证路径
    uint32_t  reserved2;    ///< 保留；必须置 0
    XmErrBound err;         ///< 误差上界；cert == XM_CERT_EXACT 时为 {0, 0}
} XmCertResult;

#if defined(__cplusplus)
/* ★ **布局冻结断言**（23 篇 §4 纪律 2）：`degraded` 是从**原 3 字节保留区**里
 *   **拆出来**的（不是尾部追加）⇒ 「拆出之后布局仍与改前逐位一致」这件事必须由
 *   编译期断言钉死，不能靠人的记忆 —— 否则某次"顺手把 `reserved` 改大 1 字节"
 *   就会静默改变 `sizeof` 与 `err` 的偏移 ⇒ 旧二进制调用方的 `err` 读到的将是
 *   别的字段。
 *   ⚠ 这几个数字是 **ABI 基线**（改前实测：`sizeof`=40、`err`@24、`workBits`@18、
 *     `reserved2`@20、`reserved`@15），不是"随便挑的"。 */
static_assert(sizeof(XmCertResult) == 40,
              "XmCertResult: sizeof 必须是 40（ABI 冻结项；改动即破坏 ABI 基线）");
static_assert(offsetof(XmCertResult, degraded) == 15,
              "XmCertResult: offsetof(degraded) 必须是 15（ABI 冻结项）");
static_assert(offsetof(XmCertResult, reserved) == 16,
              "XmCertResult: offsetof(reserved) 必须是 16（ABI 冻结项）");
static_assert(offsetof(XmCertResult, workBits) == 18,
              "XmCertResult: offsetof(workBits) 必须是 18（ABI 冻结项）");
static_assert(offsetof(XmCertResult, reserved2) == 20,
              "XmCertResult: offsetof(reserved2) 必须是 20（ABI 冻结项）");
static_assert(offsetof(XmCertResult, err) == 24,
              "XmCertResult: offsetof(err) 必须是 24（ABI 冻结项）");
static_assert(sizeof(((XmCertResult*)nullptr)->reserved) == 2,
              "XmCertResult: reserved 必须是 2 字节（布局冻结项）");
#endif

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_VERIFY_CONTRACT_H */
