/*==============================================================================
 *  XMath — 工业级数学库内核引擎
 *------------------------------------------------------------------------------
 *  文件:   Registry.h
 *  模块:   autodiff（L9 自动微分） / registry（算子导数规则注册表）
 *  职责:   算子标识、精度档、导数规则结构、注册表对象与算子目录元数据
 *  版权:   Copyright (c) 2026 XMath Project, Apache-2.0
 *------------------------------------------------------------------------------
 *  说明:
 *      **R1 规则属于「算子」，不属于「类型」**：注册表的键是「算子 × 精度档」
 *      （`XmAdOp` × `XmAdTier`），而不是"某个数类型知道怎么求导"。把规则挂在类型
 *      上（"对偶数类型知道怎么求导"）会让规则分散、无法查询覆盖率、无法对
 *      「算子 × 档」做统一审计——研究稿把这列为 AD 最重要的教训（21 篇 / 24 篇 §3
 *      已登记"AD 覆盖 L7 全族"这条例外）。⇒ 本头把**算子**作为唯一的一等公民，
 *      类型只出现在规则的**实例化**里（f32 档 / f64 档两条独立规则）。
 *
 *      **R2 同一算子的 f32 与 f64 规则必须分别注册**：两档的中间精度与舍入不同，
 *      共享一条规则会让误差界失去依据（13 篇 §2.2）。本实现中 f32 档规则以
 *      `float` 计算中间量，f64 档以 `double` 计算；两者是**同一份公式骨架**的两次
 *      实例化，不是两套独立实现。
 *
 *      **R3 未注册算子必须显式失败，禁止静默返回 0 导数**：求值路径遇到无规则的
 *      算子 ⇒ 返回 `XM_AD_UNREGISTERED` 且**不写任何出参**。未注册若被当作"导数
 *      为 0"，结果是"梯度正确但全零"，用户往往在训练数千步后才发现——这是 AD 最
 *      危险的缺陷（13 篇 §4.4）。本头因此把"注册表覆盖不全"做成**可判定量**
 *      （`XmAdRegistryInfo.missingOps`），而不是运行期才暴露的现象。
 *
 *      **R4 注册表是调用方持有的对象，不是全局单例**：静态全局可变状态会破坏线程
 *      安全与确定性（24 篇 §4 禁止清单），而"算子注册表"在语义上是**共享契约**
 *      （规则属于算子）——两者用"**对象 + 引用**"调和：规则表的内容是全库共享
 *      的**契约**，而注册表**实例**由调用方持有、可自由扩展（用户自定义算子），
 *      图通过 `XmAdGraph_SetRegistry` 绑定某个实例。库内不存在任何可变的全局状态。
 *
 *      **R5 算子目录与规则表是两件事**：目录（`XmAdOpInfo`）回答"这个算子属于哪
 *      一层、输入元数是多少、在哪些点不可微、是否分支敏感、当前构型是否支持"；
 *      规则（`XmAdRule`）回答"它的导数怎么算"。把两者揉在一起会让"不可微点说明"
 *      这种**元数据**跟着规则的实现细节漂移（13 篇 §3 的模块划分即按此二分）。
 *------------------------------------------------------------------------------
 *  依赖:   core/status、core/precision
 *  导出:   XmAdOp、XmAdTier、XmAdOpStatus、XmAdValueFn、XmAdForwardFn、
 *          XmAdReverseFn、XmAdRule、XmAdRegistryInfo、XmAdOpInfo、XmAdRegistry、
 *          XmAutodiff_CreateRegistry、XmAutodiff_DestroyRegistry、
 *          XmAutodiff_RegisterRule、XmAutodiff_UnregisterRule、
 *          XmAutodiff_QueryRule、XmAutodiff_ListRules、XmAutodiff_RegistryInfo、
 *          XmAutodiff_OpInfo、XmAutodiff_OpCount、XM_AD_UNREGISTERED
 *  不变量: ① 注册表内**不存在**同一「算子 × 档」的两条规则（重复注册被拒）；
 *          ② `missingOps` 恒为"已声明算子中无任何规则的种数"，内建注册表恒为 0；
 *          ③ 规则的 `hasValue` / `hasForward` / `hasReverse` 三者至少一项为 1
 *             （全 0 的注册被拒）
 *  线程:   reentrant（注册表实例由调用方持有；同一实例的并发写由调用方同步）
 *------------------------------------------------------------------------------
 *  变更:
 *      2026-10-22  rev1  初版（L9-T1：L9 自动微分层的算子注册表契约面）
 *      2026-10-24  rev2  **补登记 `XM_BAD_PARAM`**（26 篇 A-144 的反向判据
 *                      `--bidir` 命中本文件 1 条 ⇒ 逐条判读确认**真缺口 1 条**）：
 *                      `XmAutodiff_CreateRegistry` 补 `@retval XM_BAD_PARAM`（out
 *                      为空指针 ⇒ 坏参数；实现见 `src/Autodiff/Registry.cpp`）⇒
 *                      **纯注释变更 ⇒ 公共 API 签名与 ABI 零漂移**。
 *============================================================================*/
#ifndef XMATH_AUTODIFF_REGISTRY_H
#define XMATH_AUTODIFF_REGISTRY_H

#include "XMath/Core/Precision.h"
#include "XMath/Core/Status.h"

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ───────────────────────────────────────────────────────────────────────────
 * L9 段内错误码（13 篇 §5；段号 XM_SEG_AUTODIFF 已由 Core/Status.h 登记）
 * ──────────────────────────────────────────────────────────────────────── */

/** 求值路径遇到**无规则**的算子（13 篇 §4.4：禁止改走数值差分或返回 0 导数）。*/
#define XM_AD_UNREGISTERED XM_MAKE_STATUS(XM_SEG_AUTODIFF, 1)

/* ───────────────────────────────────────────────────────────────────────────
 * 算子标识（枚举即 ABI：值一经发布不改，只可追加）
 * ──────────────────────────────────────────────────────────────────────── */

/**
 * @brief AD 算子标识（枚举即 ABI）。[STABLE]
 * @note **算子标识与层无关**：`XM_AD_OP_LU` 的导数规则属于算子，其**求值实现**在
 *       L3（`XmLinalg_LuFactor`）；L9 只持有规则的引用，不复制 L3 的算法
 *       （24 篇 §2 的依赖面裁定）。
 */
typedef enum XmAdOp {
    XM_AD_OP_UNKNOWN = 0,  ///< 未标识算子；注册表中不得出现，查询时返回 XM_BAD_PARAM
    XM_AD_OP_ADD    = 1,   ///< a + b
    XM_AD_OP_SUB    = 2,   ///< a - b
    XM_AD_OP_MUL    = 3,   ///< a * b
    XM_AD_OP_DIV    = 4,   ///< a / b
    XM_AD_OP_NEG    = 5,   ///< -a
    XM_AD_OP_RECP   = 6,   ///< 1 / a
    XM_AD_OP_POW    = 7,   ///< a ^ b（b 为实指数；定义域 a > 0）
    XM_AD_OP_EXP    = 8,   ///< exp(a)
    XM_AD_OP_LOG    = 9,   ///< log(a)
    XM_AD_OP_SQRT   = 10,  ///< sqrt(a)
    XM_AD_OP_SIN    = 11,  ///< sin(a)
    XM_AD_OP_COS    = 12,  ///< cos(a)
    XM_AD_OP_TAN    = 13,  ///< tan(a)
    XM_AD_OP_SINH   = 14,  ///< sinh(a)
    XM_AD_OP_COSH   = 15,  ///< cosh(a)
    XM_AD_OP_TANH   = 16,  ///< tanh(a)
    XM_AD_OP_ASIN   = 17,  ///< asin(a)
    XM_AD_OP_ACOS   = 18,  ///< acos(a)
    XM_AD_OP_ATAN   = 19,  ///< atan(a)
    XM_AD_OP_ABS    = 20,  ///< |a|；在 0 处不可微
    XM_AD_OP_MAX    = 21,  ///< max(a,b)；在 a == b 处不可微
    XM_AD_OP_MIN    = 22,  ///< min(a,b)；在 a == b 处不可微
    XM_AD_OP_LERP   = 23,  ///< 线性插值 a + t*(b - a)
    XM_AD_OP_SUM    = 24,  ///< 归约求和（变元元数）；求和顺序敏感（03 篇 §8.7）
    XM_AD_OP_MATMUL = 25,  ///< 稠密矩阵乘（L3）；当前构型未提供矩阵敏感度入口
    XM_AD_OP_LU     = 26,  ///< 带主元 LU（L3）；**分支敏感**（主元选择）
    XM_AD_OP_CHOL   = 27,  ///< Cholesky 分解（L3）
    XM_AD_OP_SVD    = 28,  ///< SVD（L3）；奇异值排序处分支敏感
    XM_AD_OP_QUAD   = 29,  ///< 数值求积（L6）
    XM_AD_OP_ROOT   = 30,  ///< 求根（L6）
    XM_AD_OP_ODE    = 31,  ///< ODE 单步（L6）
    XM_AD_OP_GAMMA  = 32,  ///< Γ（L7）
    XM_AD_OP_LGAMMA = 33,  ///< log Γ（L7）
    XM_AD_OP_BESSEL = 34,  ///< 贝塞尔族 J/I/K/Y（L7）
    XM_AD_OP_HYPER  = 35,  ///< 超几何族 1F1/2F1/2F2（L7）
    XM_AD_OP_ELLIP  = 36,  ///< 椭圆积分族 K/E/Π（L7）
    XM_AD_OP_ZETA   = 37,  ///< Riemann ζ（L7；D-13：数值实现归 L7）
    XM_AD_OP_ERF    = 38   ///< 误差函数族 erf（L7）
} XmAdOp;

/// 精度档（注册键的第二个分量；13 篇 §2.1 按 Q-04 只公开 f32 / f64 两档）
typedef enum XmAdTier {
    XM_AD_TIER_F32 = 0, ///< f32 档（03 篇 §2.1）；规则以 float 计算中间量
    XM_AD_TIER_F64 = 1  ///< f64 档（默认档）；规则以 double 计算中间量
} XmAdTier;

/// 算子规则的实现状态（算子目录元数据；13 篇 §3 的 OpCatalog）
typedef enum XmAdOpStatus {
    XM_AD_OP_STATUS_EXACT       = 0, ///< 规则为闭式精确导数（不含 E4 截断误差）
    XM_AD_OP_STATUS_UNSUPPORTED = 1  ///< 规则已登记，但本构型**不支持**求导（返回 XM_UNSUPPORTED）
} XmAdOpStatus;

/**
 * @brief 算子的**值**求值函数（注册表条目的一部分）。[STABLE]
 * @param[in]  op       算子标识。
 * @param[in]  argc     输入元数。
 * @param[in]  primal   输入值数组（长度 argc）。
 * @param[out] valueOut 算子的值（**单个标量**）；失败时不写。
 * @param[in]  userData 调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @note 变元元数算子（如 `XM_AD_OP_SUM`）的 `argc` 由调用方给出。
 * @see XmAdForwardFn, XmAdReverseFn
 */
typedef XmStatus (*XmAdValueFn)(XmAdOp op, int32_t argc, const double* primal, double* valueOut,
                                 void* userData);

/**
 * @brief 算子的**前向**导数规则（切向量传播）。[STABLE]
 * @param[in]  op        算子标识。
 * @param[in]  argc      输入元数。
 * @param[in]  primal    输入值数组（长度 argc）。
 * @param[in]  tangentIn 输入切向量数组（长度 argc）。
 * @param[out] tangentOut 输出的切向量（**单个标量**）；失败时不写。
 * @param[in]  userData  调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_DOMAIN    求值点落在算子的定义域之外（如 `log` 的非正参数）。
 * @retval XM_UNSUPPORTED 本构型不支持该算子的求导。
 * @see XmAdValueFn, XmAdReverseFn
 */
typedef XmStatus (*XmAdForwardFn)(XmAdOp op, int32_t argc, const double* primal,
                                   const double* tangentIn, double* tangentOut, void* userData);

/**
 * @brief 算子的**反向**导数规则（伴随回传）。[STABLE]
 * @param[in]  op         算子标识。
 * @param[in]  argc       输入元数。
 * @param[in]  primal     输入值数组（长度 argc）。
 * @param[in]  adjOut     输出的伴随量（**单个标量**）。
 * @param[out] adjInAccum 输入伴随量的**累加**目标（长度 argc；调用方负责先清零）。
 * @param[in]  userData   调用方上下文（原样回传）。
 * @return XmStatus 成功返回 XM_OK。
 * @note 累加语义（`+=`）而非赋值语义：同一输入被多个节点引用时，伴随量必须**按
 *       固定顺序累加**才能给出逐位可复现的梯度（13 篇 §4.2）。
 * @see XmAdForwardFn
 */
typedef XmStatus (*XmAdReverseFn)(XmAdOp op, int32_t argc, const double* primal, const double* adjOut,
                                   double* adjInAccum, void* userData);

/**
 * @brief 一条导数规则（注册表条目；版本化结构，调用方必须填 `structSize`）。[STABLE]
 * @note 三条规则函数**互相独立**：前向规则算「∂f/∂a · da」，反向规则算
 *       「∂f/∂a · adj」，二者的浮点运算次序不同 ⇒ 它们的数值一致性是**真实的
 *       交叉校验**，不是同一段代码的两次调用（13 篇 §4.7 的双证要求）。
 */
typedef struct XmAdRule {
    uint32_t        structSize;      ///< 调用方必须填 sizeof(XmAdRule)
    XmAdOp          op;              ///< 算子标识
    XmAdTier        tier;            ///< 精度档；注册键的第二个分量
    uint8_t         hasValue;        ///< 1 = 提供值求值函数
    uint8_t         hasForward;      ///< 1 = 提供前向规则
    uint8_t         hasReverse;      ///< 1 = 提供反向规则
    uint8_t         branchSensitive; ///< 1 = 算子含分支 ⇒ 导数只对所走分支有效
    uint8_t         nondiffAtZero;   ///< 1 = 存在不可微点（见 nondiffNote）
    uint8_t         reserved[3];     ///< 尾部固定预留区；调用方必须置 0
    XmAdValueFn     value;           ///< 值求值函数；hasValue == 0 时为 NULL
    XmAdForwardFn   forward;         ///< 前向规则；hasForward == 0 时为 NULL
    XmAdReverseFn   reverse;         ///< 反向规则；hasReverse == 0 时为 NULL
    const char*     nondiffNote;     ///< 不可微点说明（ASCII 静态串）；无则 NULL
} XmAdRule;

/**
 * @brief 注册表覆盖率信息（版本化结构，调用方必须填 `structSize`）。[STABLE]
 * @note `missingOps` 是"注册表覆盖率"的**唯一可判定口径**（13 篇 §6 锚点 1）：
 *       它统计"已声明但**无任何规则**的算子种数"，内建注册表恒为 0。
 */
typedef struct XmAdRegistryInfo {
    uint32_t structSize; ///< 调用方必须填 sizeof(XmAdRegistryInfo)
    int64_t  ruleCount;  ///< 已注册规则条数（f32 与 f64 分别计数）
    int64_t  opCount;    ///< 已覆盖算子种数
    int64_t  missingOps; ///< 已声明但无任何规则的算子种数
} XmAdRegistryInfo;

/**
 * @brief 算子目录元数据（版本化结构，调用方必须填 `structSize`）。[STABLE]
 * @note 目录回答"这个算子是什么"，规则回答"它的导数怎么算"；两者分开，避免
 *       元数据跟着实现细节漂移（13 篇 §3 的模块划分）。
 */
typedef struct XmAdOpInfo {
    uint32_t    structSize;    ///< 调用方必须填 sizeof(XmAdOpInfo)
    int32_t     op;            ///< 算子标识（XmAdOp 取值）
    int32_t     argcMin;       ///< 最小输入元数
    int32_t     argcMax;       ///< 最大输入元数（-1 = 不限）
    uint8_t     status;        ///< XmAdOpStatus：当前构型的实现状态
    uint8_t     branchSensitive;///< 1 = 算子含分支
    uint8_t     nondiffAtZero; ///< 1 = 存在不可微点
    uint8_t     scalarNode;    ///< 1 = 可作为标量图节点
    const char* nondiffNote;   ///< 不可微点说明（ASCII 静态串）；无则 NULL
    const char* layerTag;      ///< 算子来源层（"L9" / "L3" / "L6" / "L7"）
    const char* coverageKeys;  ///< 逗号分隔的族级公共入口名后缀（如 "Gamma,BesselJ"）
    const char* statusNote;    ///< 状态说明（ASCII 静态串）；无则 NULL
} XmAdOpInfo;

/// 算子注册表（不透明；布局私有，只经 XmAutodiff_* 接口访问）
typedef struct XmAdRegistry XmAdRegistry;

/**
 * @brief 创建一个算子注册表实例（内建规则已预装）。[STABLE]
 * @param[out] out 注册表实例指针；失败时不写。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空指针（失败时不写任何出参）。
 * @retval XM_OOM 分配失败（失败时不写任何出参）。
 * @note 实例内**已预装全部内建算子**（f32 与 f64 两档）⇒ 新建实例的
 *       `missingOps` 立即为 0；调用方可在其上**追加**自定义算子。
 * @note 实例由调用方持有 ⇒ 本库**无全局可变状态**（24 篇 §4 禁止清单）。
 * @see XmAutodiff_DestroyRegistry, XmAutodiff_RegisterRule
 */
XmStatus XmAutodiff_CreateRegistry(XmAdRegistry** out);

/**
 * @brief 销毁注册表实例。[STABLE]
 * @param[in] reg 注册表实例；不可为 NULL。
 * @return XmStatus 成功返回 XM_OK。
 * @note 销毁后不得再使用该指针（调用方负责生命周期管理）。
 * @see XmAutodiff_CreateRegistry
 */
XmStatus XmAutodiff_DestroyRegistry(XmAdRegistry* reg);

/**
 * @brief 注册一条导数规则。[STABLE]
 * @param[in]  reg  注册表实例；不可为 NULL。
 * @param[in]  rule 规则；不可为 NULL，且 `structSize` 必须等于 sizeof(XmAdRule)。
 * @param[out] info 刷新后的覆盖率信息；可为 NULL。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM reg / rule 为空；`structSize` 不匹配；`op` 非法；
 *                `hasValue` / `hasForward` / `hasReverse` 全为 0；
 *                规则函数指针与对应标志不一致。
 * @retval XM_INVALID_STATE 同一「算子 × 档」已存在规则（**不允许覆盖**）。
 * @retval XM_OOM 规则数组扩容失败（失败时不写任何出参）。
 * @note **不允许覆盖**是刻意的：后注册者静默改变既有语义会让"同一构建的求值结果
 *       逐位可复现"这条承诺失效（13 篇 §4.4）；重定义须先显式注销。
 * @see XmAutodiff_UnregisterRule
 */
XmStatus XmAutodiff_RegisterRule(XmAdRegistry* reg, const XmAdRule* rule, XmAdRegistryInfo* info);

/**
 * @brief 注销一条导数规则。[STABLE]
 * @param[in] reg 注册表实例；不可为 NULL。
 * @param[in] op  算子标识。
 * @param[in] tier 精度档。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM reg 为空；op 非法；tier 非法。
 * @retval XM_INVALID_STATE 该「算子 × 档」没有规则。
 * @note 注销后该算子在两档上均无规则 ⇒ 求值路径返回 `XM_AD_UNREGISTERED`。
 * @see XmAutodiff_RegisterRule
 */
XmStatus XmAutodiff_UnregisterRule(XmAdRegistry* reg, XmAdOp op, XmAdTier tier);

/**
 * @brief 查询一条规则。[STABLE]
 * @param[in]  reg  注册表实例；不可为 NULL。
 * @param[in]  op   算子标识。
 * @param[in]  tier 精度档。
 * @param[out] out  规则副本；不可为 NULL，且 `structSize` 必须等于 sizeof(XmAdRule)。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM reg / out 为空；`structSize` 不匹配；op 或 tier 非法。
 * @retval XM_INVALID_STATE 该「算子 × 档」没有规则。
 * @note 查询得到的是**副本**：其函数指针指向库内实现，调用方**不得**释放或改写。
 * @see XmAutodiff_ListRules
 */
XmStatus XmAutodiff_QueryRule(const XmAdRegistry* reg, XmAdOp op, XmAdTier tier, XmAdRule* out);

/**
 * @brief 列举注册表中的规则（两段式）。[STABLE]
 * @param[in]  reg    注册表实例；不可为 NULL。
 * @param[out] buffer 规则数组缓冲区（容量 cap）；可为 NULL（此时只报需求数）。
 * @param[in]  cap    buffer 的容量（元素数）。
 * @param[out] count  实际条数；不可为 NULL。容量不足时写入**需求数**。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM reg / count 为空；cap < 0。
 * @retval XM_OVERFLOW buffer 容量不足（此时写入需求数，调用方扩容后重试）。
 * @note 列举顺序固定为「算子标识升序 × 精度档升序」⇒ 逐位可复现。
 * @see XmAutodiff_QueryRule
 */
XmStatus XmAutodiff_ListRules(const XmAdRegistry* reg, XmAdRule* buffer, int32_t cap, int32_t* count);

/**
 * @brief 查询注册表覆盖率信息。[STABLE]
 * @param[in]  reg 注册表实例；不可为 NULL。
 * @param[out] out 覆盖率信息；不可为 NULL，且 `structSize` 必须等于
 *                  sizeof(XmAdRegistryInfo)。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM reg / out 为空；`structSize` 不匹配。
 * @note `missingOps` 恒为 0 是**门禁量**（13 篇 §6 锚点 1）。
 * @see XmAutodiff_RegisterRule
 */
XmStatus XmAutodiff_RegistryInfo(const XmAdRegistry* reg, XmAdRegistryInfo* out);

/**
 * @brief 查询算子目录元数据。[STABLE]
 * @param[in]  op  算子标识。
 * @param[out] out 元数据；不可为 NULL，且 `structSize` 必须等于 sizeof(XmAdOpInfo)。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空；`structSize` 不匹配；op 非法。
 * @note `coverageKeys` 是**逗号分隔**的族级公共入口名后缀（如 "Gamma,LGamma"），
 *       供覆盖率对账使用：每个键都必须在 L3 / L6 / L7 的公共头里找到**真实入口**，
 *       否则该算子就是"凭空造的"。
 * @see XmAutodiff_OpCount
 */
XmStatus XmAutodiff_OpInfo(XmAdOp op, XmAdOpInfo* out);

/**
 * @brief 取已声明的算子种数（含 `XM_AD_OP_UNKNOWN`）。[STABLE]
 * @param[out] out 算子种数；不可为 NULL。
 * @return XmStatus 成功返回 XM_OK。
 * @retval XM_BAD_PARAM out 为空。
 * @note 该值是覆盖率对账的分母（`missingOps` 的上界）。
 * @see XmAutodiff_OpInfo
 */
XmStatus XmAutodiff_OpCount(int32_t* out);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* XMATH_AUTODIFF_REGISTRY_H */
