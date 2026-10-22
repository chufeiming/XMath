/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Certify.h
 *  模块:   verify（横切-V 可验证计算） / certify（误差认证与证书）
 *  职责:   标量值的**可证包围**产出、离线证书对象的生成与版本绑定校验
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **两级界必须可区分**（16 篇 §4.6）：03 篇 §3.1 只说 `XmErrBound` 是"上界"，
 *      区分"声明的上界"与"证明的上界" ⇒ 本层用 `XmCertResult.certified` 这一位
 *      把两者显式化：`certified == 1` 表示该界是**经认证路径重算并包围**出来的
 *      （可证界），`certified == 0` 表示它只是启发式估计（声明界）。
 *
 *      **认证不是证明**（16 篇 §4.6 的信任模型）：本层的可证界来自"层内自研的有向
 *      舍入区间算术 + 带严格余项界的级数"，信任模型是"信任 IEEE-754 的基本运算
 *      语义 + 信任本层的舍入实现 + 信任级数余项界的推导"。**不提供** Coq /
 *      Isabelle 验证的证明内核（16 篇 §1.2 与 §5.2）。
 *
 *      **离线证书必须版本绑定**（16 篇 §4.6 第 2 条）：证书记录产生它的库主/次
 *      版本与后端 ID/版本 ⇒ 任一不匹配 ⇒ `valid == 0` ⇒ 证书作废。校验在**读取
 *      时**进行（而非生成时）⇒ 库升级后旧证书自动作废（16 篇 §5.1 第 3 条）。
 *
 *      **标量认证的语义是"包围真值"而不是"给一个估计"**：`XmVerify_CertifyExp`
 *      等接口返回的球**必定包含**该超越函数的精确值（对输入的精确实数值而言）
 *      ⇒ L7 可以直接用它产出 L7 自己的可证误差界（D-16 的横切反向使用）。
 *------------------------------------------------------------------------------
 *  依赖:   verify/ball（XmBall）、verify/contract（XmCertResult）、core/precision、
 *          core/status、core/mem（证书对象的分配）
 *  导出:   XmCertificate、XmCertificateDesc、XmCertificateInfo、
 *          XmVerify_CertificateCreate、XmVerify_CertificateRelease、
 *          XmVerify_CertificateInfo、XmVerify_CertificateBound、
 *          XmVerify_CertifyExp、XmVerify_CertifyLog、XmVerify_CertifySin、
 *          XmVerify_CertifyCos、XmVerify_CertifySqrt
 *  不变量: ① 认证接口返回的球**必定包含**真值（`certified == 1`）；
 *          ② 失败路径不写 `out` 与 `res` 的任何字段；
 *          ③ 证书对象不可变；版本不匹配时 `valid == 0`；
 *          ④ `XmCertificateInfo.reserved` 恒为 0
 *  线程:   immutable（纯函数，无状态）；证书对象创建后可被任意线程只读共享
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（W3-V01：横切-V 可验证计算层首批）
 *============================================================================*/
#ifndef XMATH_VERIFY_CERTIFY_H
#define XMATH_VERIFY_CERTIFY_H

#include "XMath/Verify/Ball.h"
#include "XMath/Verify/Contract.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/// 离线证书对象（不透明；布局私有，只经 XmVerify_Certificate* 接口访问）
typedef struct XmCertificate XmCertificate;

/// 离线证书的**描述符**（生成证书时的环境与被认证的包围球）
/// @note 这就是 16 篇 §4.6 第 2 条的版本绑定信息载体：离线证书由可信脚本在
///       **特定版本组合**上生成，运行时据此判断该证书是否仍然有效
typedef struct XmCertificateDesc {
    uint32_t structSize;      ///< 调用方必须填 sizeof(XmCertificateDesc)
    uint32_t libVersionMajor; ///< 产生该证书的 XMath 主版本；与运行时不匹配则证书失效
    uint32_t libVersionMinor; ///< 产生该证书的 XMath 次版本；与运行时不匹配则证书失效
    uint32_t backendId;       ///< 后端标识（0 = 内置精确算术；其余见 XmVerify_BackendId）
    uint32_t backendVersion;  ///< 后端版本；与运行时不匹配则证书失效
    int64_t  precisionBits;   ///< 生成时使用的精度（位）；<= 0 判坏参数
    double   center;          ///< 被认证的包围球球心
    double   radius;          ///< 被认证的包围球半径（须 >= 0 且有限）
} XmCertificateDesc;

/// 证书的运行时校验信息（版本绑定结论）
typedef struct XmCertificateInfo {
    uint32_t structSize;      ///< 调用方必须填 sizeof(XmCertificateInfo)
    uint32_t libVersionMajor; ///< 产生该证书的 XMath 主版本
    uint32_t libVersionMinor; ///< 产生该证书的 XMath 次版本
    uint32_t backendId;       ///< 后端标识
    uint32_t backendVersion;  ///< 后端版本
    int64_t  precisionBits;   ///< 生成时使用的精度（位）
    uint8_t  valid;           ///< 1 = 与当前运行时的版本组合一致；0 = 证书已作废
    uint8_t  reserved[7];     ///< 保留；必须置 0
} XmCertificateInfo;

/**
 * @brief 生成一个离线证书对象（不可变）。[EVOLVING]
 * @param[in]  desc  证书描述符（须填 `structSize`）。
 * @param[out] out   新建证书句柄；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         证书已生成。
 * @retval XM_BAD_PARAM  出参为空、`desc->structSize` 不匹配、半径为负或非有限、
 *                        球心为 NaN、`precisionBits <= 0`。
 * @retval XM_OOM       内存不足。
 * @note 证书对象**不可变**：生成后只读；版本绑定在**读取时**校验（16 篇 §5.1 第 3 条）。
 * @see XmVerify_CertificateInfo(), XmVerify_CertificateRelease()
 */
XmStatus XmVerify_CertificateCreate(const XmCertificateDesc* desc, XmCertificate** out);

/**
 * @brief 释放离线证书对象。[EVOLVING]
 * @param[in] c  证书句柄；传 NULL 时无操作（空指针安全）。
 * @return XmStatus 恒返回 XM_OK。
 * @note 释放后句柄失效，再次使用是调用方违约（16 篇 §1.2 的对象生命周期约定）。
 * @see XmVerify_CertificateCreate()
 */
XmStatus XmVerify_CertificateRelease(XmCertificate* c);

/**
 * @brief 取证书的运行时校验信息（含版本绑定结论）。[EVOLVING]
 * @param[in]  c    证书句柄。
 * @param[out] out  校验信息；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         信息已取出。
 * @retval XM_BAD_PARAM  出参为空、`out->structSize` 不匹配或证书句柄为 NULL。
 * @note **版本不匹配不是失败**：本函数恒返回 XM_OK，并把 `out->valid` 置 0 ⇒
 *       "证书作废"是**数据**（一条结论），不是**错误**（一次计算失败）⇒ 不违反
 *       "失败不写出参"（22 篇 §3.1）。
 * @note 判定口径：库主版本与次版本**都**必须与当前运行时一致，且后端 ID 与
 *       后端版本必须一致（16 篇 §4.6 第 2/3 条）。
 * @see XmVerify_CertificateCreate()
 */
XmStatus XmVerify_CertificateInfo(const XmCertificate* c, XmCertificateInfo* out);

/**
 * @brief 取证书所认证的包围球。[EVOLVING]
 * @param[in]  c    证书句柄。
 * @param[out] out  被认证的球；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         球已取出。
 * @retval XM_BAD_PARAM  出参为空或证书句柄为 NULL。
 * @note 取出的球是**证书生成时**的包围球；证书是否仍然有效由
 *       `XmVerify_CertificateInfo` 判定（两者分开，避免"取出即有效"的误解）。
 * @see XmVerify_CertificateInfo()
 */
XmStatus XmVerify_CertificateBound(const XmCertificate* c, XmBall* out);

/**
 * @brief 标量自然指数的**可证包围**（球必定包含真值）。[STABLE]
 * @param[in]  x    自变量（有限实数）。
 * @param[out] out  包围球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；`res->certified == 1`。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、`x` 为 NaN 或 ±Inf。
 * @retval XM_NUMERIC    结果溢出（真值超出 f64 量程）⇒ 失败路径不写 `out`/`res`。
 * @note 与 `XmVerify_BallExp` 的区别：本接口的输入是**精确的标量**（不是球），
 *       输出是"该标量的超越函数值的包围球"——这正是 L7 产出可证误差界所需的
 *       原语（D-16）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + 级数截断余项（均计入半径）。
 * @see XmVerify_BallExp(), XmVerify_CertifyLog()
 */
XmStatus XmVerify_CertifyExp(double x, XmBall* out, XmCertResult* res);

/**
 * @brief 标量自然对数的**可证包围**（球必定包含真值）。[STABLE]
 * @param[in]  x    自变量（有限实数，须 > 0）。
 * @param[out] out  包围球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；`res->certified == 1`。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、`x` 为 NaN/±Inf 或 `x <= 0`。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + 级数截断余项。
 * @see XmVerify_BallLog(), XmVerify_CertifyExp()
 */
XmStatus XmVerify_CertifyLog(double x, XmBall* out, XmCertResult* res);

/**
 * @brief 标量正弦的**可证包围**（球必定包含真值）。[STABLE]
 * @param[in]  x    自变量（有限实数）。
 * @param[out] out  包围球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；`res->certified == 1`。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、`x` 为 NaN 或 ±Inf。
 * @note 归约用的 π 是**带界的量**（16 篇 §4.1.1）：其区间宽度计入半径。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + 级数截断余项 + π 的带界宽度。
 * @see XmVerify_CertifyCos()
 */
XmStatus XmVerify_CertifySin(double x, XmBall* out, XmCertResult* res);

/**
 * @brief 标量余弦的**可证包围**（球必定包含真值）。[STABLE]
 * @param[in]  x    自变量（有限实数）。
 * @param[out] out  包围球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；`res->certified == 1`。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、`x` 为 NaN 或 ±Inf。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入** + 级数截断余项 + π 的带界宽度。
 * @see XmVerify_CertifySin()
 */
XmStatus XmVerify_CertifyCos(double x, XmBall* out, XmCertResult* res);

/**
 * @brief 标量平方根的**可证包围**（球必定包含真值）。[STABLE]
 * @param[in]  x    自变量（有限实数，须 >= 0）。
 * @param[out] out  包围球；成功时写入，失败时不写。
 * @param[out] res  可判定性与误差界；成功时写入，失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_OK         求值成功；`res->certified == 1`。
 * @retval XM_BAD_PARAM  出参为空、`res->structSize` 不匹配、`x` 为 NaN/±Inf 或 `x < 0`。
 * @note 平方根用**牛顿迭代 + 有向舍入**求界 ⇒ 界极紧（二次收敛）。
 * @note 误差来源分类（03 篇 §3.2）：**E1 舍入**。
 * @see XmVerify_BallSqrt()
 */
XmStatus XmVerify_CertifySqrt(double x, XmBall* out, XmCertResult* res);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_VERIFY_CERTIFY_H */
