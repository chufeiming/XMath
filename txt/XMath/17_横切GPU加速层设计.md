# 17 —— 横切·GPU 加速层设计

> 身份定位：横切-G 是 XMath 的**GPU 加速横切层**，职责是设备管理与上下文、归约与批处理核、**非确定性路径的显式标注**、降精度模式的自检、CPU oracle 反查与无 GPU 时的透明回退。
>
> 分工：本篇定横切-G 的**设备契约、归约顺序契约、非确定性标注要求、误差门禁分档与回退语义**；精度 / 误差 / 可判定性 / 确定性语义一律引用 03 篇；工程纪律引用 01 篇；测试判据引用 21 篇；跨层归属引用 24 篇；生态对标引用 27 篇；生态证据引用「`01_研究/02 篇 §L11`」。
>
> ⚠ **D-07：GPU 路径在 API、文档、基准中显式标为非确定性路径**；GPU 端 FMA 不可关 ⇒ 位级一致在 GPU 上天然破产。
>
> 本篇状态：~~◯ 未开始（设计态）~~ → **◐ 部分落地**（2026-10-25，W-GPU 交卷）：
> 公共头 `Gpu/{Device,Reduce,Verify}` 已冻结并落地；**CPU 参考后端**已实现
> （设备能力查询 / 上下文 / 精度自检 / 归约核 / 批处理核 / CPU oracle 反查 /
> 透明回退标注）；**GPU 后端（CUDA / cuBLAS / Kokkos）本版未实现**。
> 本篇正文中出现的全部 `Xm*` 符号在落地时按本篇 §2 的提案**收窄**，
> 收窄项与待裁项逐条登记在 **§7**。

---

## 1. 定位、职责与边界（`src/Gpu/`）

> 对标来源：cuBLAS / cuFFT（GPU BLAS / FFT）、rocBLAS、MAGMA（LAPACK 风格接口、含 MAGMA BLAS）、Kokkos（C++ 性能可移植编程模型，后端支持 CUDA / HIP / SYCL / HPX / OpenMP / C++ threads，生态含 kokkos-kernels 的 batched 核，并被 mdspan（P0009）/ stdBLAS（P1673）引用）✅ —— 见「`01_研究/02 篇 §L11`」。
>
> 为什么这么选：研究稿对 GPU 的核心判断是「**XMath GPU 层的正确性必须由 CPU 侧 oracle 反查，不能依赖 GPU 自身声称的误差界**」✅，且"Kokkos 的价值在于同一份源码在 CPU/GPU 上跑（性能可移植）"✅。⇒ 本层的自研范围被压缩为**设备管理 + 归约 / 批处理核 + 契约与门禁**，**不自研数学内核**（§1.2）。

### 1.1 本层职责（五条，穷尽）

1. **设备管理与上下文**：设备枚举 / 选择、上下文的显式创建与销毁、设备与主机内存的显式搬运。
2. **归约与批处理核**：sum / min / max / 范数类归约，以及"一批独立小问题"的批处理；**求和顺序必须可声明**（03 篇 §8.7）。
3. **非确定性标注**：GPU 路径在 **API / 文档 / 基准** 三处**显式**标为非确定性路径（§4.1）。
4. **降精度模式的自检**：TF32 等模式**默认禁用** + 运行时查询**实际生效**的精度模式并断言（§4.2）。
5. **CPU oracle 反查与透明回退**：误差门禁按规模分档（§4.3）；无 GPU 时**语义等价**回退且**调用方不改代码**（§4.4）。

### 1.2 本层明确不做

| 不做 | 由谁负责 | 理由 |
|---|---|---|
| **自研 GPU 线性代数内核** | cuBLAS / MAGMA / Kokkos-kernels | 研究取舍：Kokkos 提供性能可移植与 batched 核 ✅；自研数学内核违反 00 篇 §1.3 的分工原则 |
| **自研 GPU FFT** | cuFFT | 同上 |
| **GPU 端特殊函数库** | 无 | 研究稿陷阱 ③：**Kokkos 不提供数学函数**（需配 kokkos-kernels 与自己的 special-function 实现）✅ ⇒ 特殊函数 GPU 化**不承诺** |
| **多 GPU / 跨节点分布式** | 无 | 内核不做分布式（24 篇 §1 判据 3）|
| **GPU 端精确算术 / 球算术** | 无 | 与 D-07 的非确定性标注冲突；认证计算只在 CPU 侧（16 篇）|
| **隐式统一内存（managed memory）** | 无 | 会掩盖传输代价并让"零拷贝"变成不可控的页迁移 ⇒ 搬运必须显式（§4.7）|
| **GPU 端自研的数学语义** | 归各自层 | 24 篇 §2：`Gpu/` 依赖面仅 `Core/`，"**不承载层内业务逻辑**"⇒ L3 / L7 的核代码归属各自层（§1.3）|

### 1.3 依赖纪律

- 向下依赖：**仅 `Core/`**（24 篇 §2 已登记）。
- **不得**依赖 `Linalg/` / `Numeric/` / `Special/` ⇒ 归约 / 批处理核是**通用**的（对 f64 缓冲做逐元素与归约），**不承载数学语义**。
- **被反向使用**：L3 / L6 / L7 若要上 GPU，其**核代码归属各自层**（可向下 include `Gpu/Device.h`），本层只提供设备 / 搬运 / 归约设施 ⇒ **不产生新的跨层例外**（§6.1a）。
- 禁全局可变状态（24 篇 §4）⇒ 上下文**必须显式创建 / 销毁**，不使用隐式全局上下文。

### 1.4 本层的诚实边界

- **GPU 路径的正确性不能自证**：GPU 端后端默认**不做正确舍入**（除少数 GEMM 变体）✅ ⇒ 只能由 CPU 侧 oracle 反查。
- **非确定性不是缺陷，是路径属性**：D-07 把 GPU 路径整体排除在位级可复现承诺之外 ⇒ 本层不试图"修复"它，只负责**标清楚**并给出**误差门禁**。
- **性能数字不承诺**：GPU 加速的收益依设备与问题形态而变 ⇒ 基准报告按设备型号分组，不给"加速比保证"。

### 1.5 未覆盖范围（如实登记）

> 纪律：01 篇 §9 第 8 条（未覆盖范围逐条列出）；第 5 条（阴性结论也占一节）。

| 未覆盖项 | 说明 |
|---|---|
| 自研 GPU 线性代数 / FFT 内核 | 明确不做（§1.2）|
| GPU 端特殊函数 | 明确不做（Kokkos 不提供数学函数 ✅）|
| 多 GPU / 跨节点分布式 | 不做 |
| GPU 端精确算术 / 球算术 | 不做（认证在 CPU 侧）|
| 隐式统一内存 | 不做（搬运显式）|
| cuBLAS TF32 的具体 API 名 | 研究稿标为**未直接验证**⚠️ ⇒ 本篇只写行为要求（§4.2），API 绑定在实现阶段补验证并回填 |
| GPU 路径的位级可复现承诺 | **明确不承诺**（D-07）⇒ 文档不再承诺 |
| L3 / L6 / L7 的**数学核**在 GPU 上的实现 | 归各自层；本层只提供设备 / 搬运 / 归约设施 |

---

## 2. 数据结构与核心架构（`include/XMath/Gpu/`）

> 对标来源：MAGMA 的 LAPACK 风格接口与混合 CPU/GPU 算法 ✅；Kokkos-kernels 的 batched 核 ✅；cuBLAS 的精度模式开关 ⚠️（**未直接验证 API 细节**，见 §4.2）—— 见「`01_研究/02 篇 §L11`」。
>
> 为什么这么选：公共 ABI 只能冻结布局 ⇒ 设备 / 上下文用**不透明句柄**；归约顺序、精度模式、确定性模式用**枚举**显式承载 ⇒ 这些是"调用方必须知情并选择"的语义，必须在 ABI 上可见。

### 2.1 设备与上下文

```c
typedef struct XmGpuDevice XmGpuDevice; /*!< 不透明；布局私有，只经 XmGpu* 接口访问 */
typedef struct XmGpuContext XmGpuContext; /*!< 不透明；布局私有，只经 XmGpu* 接口访问 */

typedef struct XmGpuDeviceInfo {
    uint32_t  structSize;   /*!< 调用方必须填 sizeof(XmGpuDeviceInfo) */
    int32_t   deviceIndex;  /*!< 设备序号；>= 0 */
    char      name[64];     /*!< 设备名（ASCII，NUL 结尾）*/
    int64_t   globalMemoryBytes; /*!< 全局显存字节数 */
    int64_t   memoryBandwidthBytesPerSec; /*!< 显存带宽（估计值；0 = 未知）*/
    int32_t   computeMajor; /*!< 计算能力主版本 */
    int32_t   computeMinor; /*!< 计算能力次版本 */
    uint8_t   supportsFullPrecisionOnly; /*!< 1 = 该设备**只能**全精度（无降精度模式）*/
    uint8_t   reducedPrecisionForced;    /*!< 1 = 设备 / 驱动**强制**降精度且不可关 */
    uint8_t   reserved[6];  /*!< 保留；必须置 0 */
} XmGpuDeviceInfo;
```

- `reducedPrecisionForced` 是**自检的前置信息**：设备本身强制降精度时，**任何**"全精度模式"的请求都不可能被满足 ⇒ 直接在能力层暴露，而不是等到算完再发现。

### 2.2 执行策略

```c
typedef enum XmGpuDeterminism {
    XM_GPU_DET_NONE = 0,        /*!< 不做任何确定性承诺（**默认**）*/
    XM_GPU_DET_REPRODUCIBLE = 1, /*!< 固定归约顺序 ⇒ 同设备同版本逐位可复现 */
    XM_GPU_DET_VERIFIED = 2     /*!< 在 REPRODUCIBLE 之上，附带 CPU oracle 反查 */
} XmGpuDeterminism;

typedef enum XmGpuReduceOrder {
    XM_GPU_REDUCE_TREE = 0,        /*!< 树形归约（默认，最快；顺序依赖设备与批大小）*/
    XM_GPU_REDUCE_SEQUENTIAL = 1,  /*!< 固定顺序（可复现，最慢）*/
    XM_GPU_REDUCE_COMPENSATED = 2  /*!< 补偿求和（精度更高；**不**保证与 CPU 逐位相同）*/
} XmGpuReduceOrder;

typedef struct XmGpuPolicy {
    uint32_t        structSize;  /*!< 调用方必须填 sizeof(XmGpuPolicy) */
    int32_t         deviceIndex; /*!< 目标设备；< 0 = 默认设备 */
    int32_t         batchSize;   /*!< 批处理批大小；<= 0 = 由实现选取 */
    XmGpuDeterminism determinism;/*!< 确定性模式（默认 XM_GPU_DET_NONE）*/
    XmGpuReduceOrder reduceOrder;/*!< 归约顺序（默认树形）*/
    uint8_t         requireDevice;/*!< 1 = **必须**在 GPU 上执行，不允许回退 */
    uint8_t         requireFullPrecision; /*!< 1 = 必须全精度；自检失败即失败（不回退）*/
    uint8_t         reserved[6]; /*!< 保留；必须置 0 */
} XmGpuPolicy;
```

- **策略是显式的**：确定性模式与归约顺序**由调用方选**，而不是"库给一个默认值并悄悄承诺"⇒ 承诺与实现一一对应。
- `requireDevice` / `requireFullPrecision` 让"不许回退"成为**可表达的要求**（§4.4）。

### 2.3 结果信息（**非确定性标注的载体**）

```c
typedef struct XmGpuResultInfo {
    uint32_t  structSize;  /*!< 调用方必须填 sizeof(XmGpuResultInfo) */
    uint32_t  flags;       /*!< 标志位；见 XM_GPU_FLAG_* */
    int32_t   deviceIndex; /*!< 实际执行设备；回退时为 -1 */
    int64_t   batchCount;  /*!< 实际批次数 */
    int64_t   elementCount;/*!< 实际处理元素总数 */
    XmCert    cert;        /*!< 可判定性（03 篇 §4）；GPU 路径通常为 UNVERIFIED */
    XmErrBound err;        /*!< 误差上界；GPU 路径的界**按 §4.3 放宽** */
} XmGpuResultInfo;

#define XM_GPU_FLAG_NON_DETERMINISTIC  0x0001u /*!< **本结果来自非确定性路径**（D-07）*/
#define XM_GPU_FLAG_FALLBACK_CPU       0x0002u /*!< 无 GPU，已回退 CPU 路径 */
#define XM_GPU_FLAG_REDUCED_PRECISION  0x0004u /*!< 实际以降精度模式执行（异常情况）*/
#define XM_GPU_FLAG_FULL_PRECISION_VERIFIED 0x0008u /*!< 已自检：实际生效模式为全精度 */
#define XM_GPU_FLAG_CPU_ORACLE_CHECKED 0x0010u /*!< 已完成 CPU oracle 反查 */
```

- **`XM_GPU_FLAG_NON_DETERMINISTIC` 默认置位** ⇒ 任何拿到结果的调用方都能**在代码里**看到这条路径属性，而不只是在文档里。

### 2.4 精度模式查询

```c
typedef enum XmGpuPrecisionMode {
    XM_GPU_PREC_UNKNOWN = 0,      /*!< 未知（后端不提供查询能力）*/
    XM_GPU_PREC_FULL = 1,         /*!< 全精度 */
    XM_GPU_PREC_REDUCED = 2       /*!< 降精度（尾数被截断）*/
} XmGpuPrecisionMode;

typedef struct XmGpuPrecisionStatus {
    uint32_t          structSize; /*!< 调用方必须填 sizeof(XmGpuPrecisionStatus) */
    XmGpuPrecisionMode requested; /*!< 本次请求的精度模式 */
    XmGpuPrecisionMode effective; /*!< **实际生效**的精度模式（查询所得，非设置所得）*/
    int64_t           mantissaBits;/*!< 有效尾数位数；0 = 未知 */
    uint8_t           verified;    /*!< 1 = effective 来自运行时查询并已断言 */
    uint8_t           reserved[7]; /*!< 保留；必须置 0 */
} XmGpuPrecisionStatus;
```

- **"请求的模式"与"实际生效的模式"是两个字段** ⇒ 自检的本质就是把这两个字段**比较**（§4.2）。

### 2.5 公共 ABI 入口（提案）

```c
/* 设备与上下文 */
XmStatus XmGpu_DeviceCount(int32_t* count);
XmStatus XmGpu_DeviceInfo(int32_t deviceIndex, XmGpuDeviceInfo* out);
XmStatus XmGpu_ContextCreate(int32_t deviceIndex, XmGpuContext** out);
XmStatus XmGpu_ContextDestroy(XmGpuContext* ctx);
XmStatus XmGpu_PrecisionStatus(const XmGpuContext* ctx, XmGpuPrecisionStatus* out);

/* 归约与批处理（f64 缓冲，通用、无数学语义） */
XmStatus XmGpu_ReduceSum(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info);
XmStatus XmGpu_ReduceMin(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info);
XmStatus XmGpu_ReduceMax(const XmGpuPolicy* policy, const double* values, int64_t count,
                          double* result, XmErrBound* err, XmGpuResultInfo* info);
XmStatus XmGpu_ReduceNorm2(const XmGpuPolicy* policy, const double* values, int64_t count,
                            double* result, XmErrBound* err, XmGpuResultInfo* info);
XmStatus XmGpu_BatchApply(const XmGpuPolicy* policy, const double* in, int64_t count,
                          double* out, XmGpuResultInfo* info);
```

- 数值函数带 `XmErrBound`（03 篇 §8 范式 1）；**失败不写出参**（22 篇 §3.1）。
- **工作量指标不进 ABI**（Q-09）：批次数、元素数是**输入规模的回声**（可从 `count` 推出），**不是** FLOPs / 迭代次数 ⇒ 不违反 Q-09；真正的 FLOPs / 迭代次数只在基准报告里。

---

## 3. 模块划分（`src/Gpu/`）

> 纪律：源文件**显式逐个登记**（01 篇 §1，禁 glob）；一个文件恰好一个可陈述的职责（01 篇 §7.1）。本层单独成册 `cmake/layers/LGPU.cmake`（20 篇 §目录表）。

| 文件 | 职责 |
|---|---|
| `src/Gpu/Device.cpp` | 设备枚举、设备信息、能力查询 |
| `src/Gpu/Context.cpp` | 上下文创建 / 销毁、设备内存分配 / 释放 |
| `src/Gpu/Transfer.cpp` | 主机 ↔ 设备显式搬运（H2D / D2H）|
| `src/Gpu/Precision.cpp` | 精度模式设置与**实际生效模式查询**（自检的落点）|
| `src/Gpu/Reduce.cpp` | 归约核（sum / min / max / norm2）与**归约顺序实现**（树形 / 固定 / 补偿）|
| `src/Gpu/Batch.cpp` | 批处理核（批内独立、无共享状态）|
| `src/Gpu/Policy.cpp` | 策略校验、默认值、模式到内核的映射 |
| `src/Gpu/Oracle.cpp` | CPU oracle 反查（误差测量与门禁判定，§4.3）|
| `src/Gpu/BackendCuda.cpp` | `XM_HAVE_CUDA` 分支（设备 API 与核启动）|
| `src/Gpu/BackendCublas.cpp` | `XM_HAVE_CUBLAS` 分支（**只做对接**：精度模式设置 + 第三方核调用）|
| `src/Gpu/BackendKokkos.cpp` | `XM_HAVE_KOKKOS` 分支（性能可移植后端对接）|

---

## 4. 关键算法与纪律

### 4.1 **D-07 的落实：非确定性标注必须到三个地方**

| 落点 | 具体做法 | 为什么 |
|---|---|---|
| **API** | 全部 GPU 入口返回 `XmGpuResultInfo`，且**默认**置 `XM_GPU_FLAG_NON_DETERMINISTIC` | 只写在文档里 ⇒ 调用方不看文档就不知道自己的结果不可复现 |
| **文档** | 公共头每个 GPU 函数的 `@warning` 写明"**本路径为非确定性路径（D-07），不纳入 03 篇 §6 的位级可复现承诺**" | 头注释是冻结契约的一部分（23 篇）|
| **基准** | 基准名带 `gpu-nd` 标记；基准报告头部打印"**非确定性路径**"；报告显式区分 CPU / GPU 两组数字 | 基准数字会被单独引用 ⇒ 数字旁边必须带路径属性 |
| **诊断** | 启用 GPU 后端时，进程诊断输出打印"已启用 GPU（非确定性）路径" | 与 `XM_FP_FAST` 的自报要求同一精神（03 篇 §6.3）|

**在 GPU 路径上**不成立**的承诺（逐条）**：

| 承诺 | 在 GPU 路径上 | 理由 |
|---|---|---|
| 跨平台逐位一致（03 篇 §6.1）| ❌ **不成立** | GPU 端 FMA 不可关（多数 GPU 只支持融合运算）✅ |
| 同输入同构建逐位一致 | ⚠ **仅在受限条件下成立**（§4.5）| 归约顺序、批大小、设备均影响结果 |
| 与 CPU 路径逐位一致 | ❌ **不成立** | FMA 差异 + 归约顺序差异 |
| 误差界是**上界** | ✅ 仍成立，但**按 §4.3 放宽** | GPU 端后端默认不做正确舍入 ✅ |
| `XM_CERT_EXACT` / 可判定性 | ❌ GPU 路径通常只给 `XM_CERT_UNVERIFIED` | 认证在 CPU 侧做（16 篇）|

- **出处**：D-07（28 篇 §1）；「`01_研究/02 篇 §L11`」已知陷阱 ① ✅；03 篇 §6.3（自报放弃可复现性）。

### 4.2 TF32 等降精度模式：**默认禁用 + 自检**

- **默认禁用**：任何 GPU 线性代数后端在上下文创建时**必须**把精度模式显式设置为**全精度**；禁止沿用后端的默认值（cuBLAS 的 TF32 模式在 Ampere+ 会把尾数截到 10 位 ⚠️，"**默认开启即破坏精度契约**"⚠️）。
- **自检（三步，必须全做）**：
  1. **设置**：显式请求全精度模式；
  2. **查询**：运行时**查询实际生效的模式**（`XmGpu_PrecisionStatus.effective`）——**不是**"我设置了什么"；
  3. **断言**：`effective == XM_GPU_PREC_FULL` ⇒ 置 `XM_GPU_FLAG_FULL_PRECISION_VERIFIED`；否则 ⇒ 按策略处置（`requireFullPrecision = 1` ⇒ 失败；否则回退 CPU 并置 `XM_GPU_FLAG_REDUCED_PRECISION` + 诊断）。
- **为什么必须"查实际"**：驱动 / 后端可能在某些路径上**强制**降精度而不改变设置值（`XmGpuDeviceInfo.reducedPrecisionForced` 就是为此存在）⇒ 只查"设置"等于没查。
- ⚠ **证据等级**：研究稿把 cuBLAS 的 TF32 **API 细节**标为"**未直接验证**"⚠️ ⇒ **本篇不写具体的 cuBLAS API 名**，只写**行为要求**（可验证的机制：默认关 + 查实际 + 断言）；具体 API 绑定在实现阶段补验证并回填本篇（登记为待办）。
- **出处**：「`01_研究/02 篇 §L11`」已知陷阱 ② ⚠️；D-07。

### 4.3 CPU oracle 反查：误差门禁**按规模分档**

- **机制**：每个 GPU 核的结果与 **CPU 参考实现**（f64 串行 / 补偿实现）逐例比对，判据**按规模分档**：

| 规模（归约长度 n）| 门禁 | 依据 |
|---|---|---|
| `n <= 1e3` | `rel_err <= 8 ulp` | 小规模下 GPU 与 CPU 的差异只来自 FMA 与归约顺序 |
| `1e3 < n <= 1e6` | `rel_err <= C·log2(n)·u`（`u = 2^-53`，`C = 4`）| 树形归约的误差随 `log2(n)` 增长 |
| `n > 1e6` | `rel_err <= C·log2(n)·u` **且** 逐块误差不随块数线性增长 | 防止"分块越多误差越大"的实现缺陷 |

- **常数 `C = 4` 是工程估算**（登记为可推翻项）；分档的理由与 21 篇 §4.3「**不得用全局常量**」一致：病态输入要按条件数放大，规模也要按分档。
- **系统性偏差检查（必做）**：在大量随机输入上，统计 `rel_err` 的均值 ⇒ 归约顺序不同会带来**系统性偏差**（不是纯随机噪声）⇒ 判据：`|mean(rel_err)| <= 4·std/sqrt(N)` ⇒ 否则判红（"GPU 比 CPU 系统性地偏大"是实现缺陷，不是舍入）。
- **为什么不能靠 GPU 自报**：GPU 后端默认不做正确舍入 ✅ ⇒ 其自报的"误差"不构成上界。
- **出处**：「`01_研究/02 篇 §L11`」误差保证行 ✅；21 篇 §4.3（双阈值判据、按族配置）、§4.4（ULP 分档）。

### 4.4 无 GPU 时的**透明回退**

- **回退的三个条件**：
  1. **语义等价**：回退后的结果满足**同一份契约**（同样的误差界、同样的可判定性语义、同样的收敛判据）⇒ 差别只在**性能**，不在**语义**。⚠ 诚实的限定：GPU 路径与 CPU 路径**数值不逐位相同** ⇒ "语义等价"= 契约等价，**不是**数值相等。
  2. **调用方不改代码**：入口签名不变；无 GPU 时自动走 CPU 路径，并在 `XmGpuResultInfo.flags` 置 `XM_GPU_FLAG_FALLBACK_CPU`。
  3. **零 GPU 依赖**：回退判定必须发生在**加载 / 初始化任何 GPU 运行时之前** ⇒ 无 GPU 的机器上**不引入** CUDA 运行时依赖（这是"零强制外部依赖"承诺的一部分，ADR-3）。
- **回退不是静默的**：发生回退时**必须**发诊断 ⇒ 否则用户会以为在用 GPU 而实际是 CPU（性能解释会全错）。
- **"不许回退"如何表达**：`policy.requireDevice = 1`（无设备 ⇒ `XM_UNSUPPORTED`）与 `policy.requireFullPrecision = 1`（精度自检失败 ⇒ `XM_UNSUPPORTED`）。
- **为什么回退必须语义等价**：否则"同一份代码在有 GPU / 无 GPU 的机器上给出不同语义"⇒ 库就变成了两个产品（03 篇 §7 硬纪律的精神）。

### 4.5 **位级一致性的边界**（GPU 上能做到的最强保证）

- **最强可承诺的表述**：*同一输入 + 同一设备型号 + 同一驱动版本 + 同一库版本 + 同一归约顺序 + 同一批大小 ⇒ 逐位一致*。
- **明确不承诺**：
  - **跨设备不保证**（不同 GPU 型号 ⇒ 不同的 FMA 实现 / 不同的树形归约分块）；
  - **跨库版本不保证**（核的算法改进会改末位）；
  - **跨批大小不保证**（归约分块改变 ⇒ 归约顺序改变）；
  - **跨归约顺序模式不保证**（树形 / 固定 / 补偿三者的结果本就不同）。
- **补偿算法不解决问题**：`XM_GPU_REDUCE_COMPENSATED` 提高精度，但补偿算法自身的运算次序同样依赖设备 ⇒ **不**承诺与 CPU 的 Kahan 结果逐位相同（只承诺精度更接近）。
- **与 03 篇 §6.1 的关系**：03 篇承诺的是"**同一输入、同一构建配置下**，同一函数在 x86-64 与 ARM64、Windows / Linux / macOS 上给出逐位相同的结果"⇒ **GPU 路径不在该承诺范围内**（D-07 明确排除）⇒ 本节给出的是**更弱但明确**的 GPU 侧承诺，而不是把 03 篇的承诺稀释成"大部分成立"。
- **出处**：D-07；「`01_研究/02 篇 §L11`」已知陷阱 ① ✅。

### 4.6 归约与批处理核

- **归约核的求和顺序必须可声明**（03 篇 §8.7：归约类算法必须声明求和顺序）⇒ 三种模式显式暴露（§2.2），并在 API 文档、基准名中体现。
- **批处理核**：把 `count` 个**独立**小问题按 `batchSize` 分批并行 ⇒ 批内元素互不依赖 ⇒ **批处理本身不引入**额外不确定性（不确定性来自核内归约，不来自批次划分）⇒ 但**批大小会改变归约分块**⇒ 批大小属于"可复现条件"的一部分（§4.5）。
- **不做隐式统一内存**：搬运显式（§1.2）。
- **不承载数学语义**：归约核只做 sum / min / max / norm2 等**通用**操作；任何带数学语义的加速（如特殊函数）**必须**落在各自的层（L3 / L7），本层不提供。

### 4.7 设备管理与上下文

- **显式上下文**：`XmGpu_ContextCreate` / `Destroy`；**无全局隐式上下文**（24 篇 §4 禁全局可变状态）。
- **设备选择**：`deviceIndex >= 0` 显式选择；`< 0` = 默认设备（设备 0）；选择结果**回报**在 `XmGpuResultInfo.deviceIndex`（调用方可确认实际用了哪块卡）。
- **线程安全**：上下文**不是**线程安全的（同一上下文不得并发提交）⇒ 文档写死；多线程场景各自建上下文。
- **显存管理**：显式分配 / 释放；分配失败 ⇒ `XM_OOM`（与"算不动了"区分，03 篇 §5.1.1）。
- **诊断**：上下文创建失败（驱动异常 / 设备被独占）⇒ 诊断 + 回退（§4.4）。

### 4.8 性能与基准纪律

- 基准报告必须含：**设备型号、驱动版本、库版本、归约顺序模式、批大小**五项元数据 ⇒ 缺一项则该数字**不可解释**。
- 基准名带 `gpu-nd`（非确定性路径）（§4.1）。
- **不承诺加速比**：收益依设备与问题形态而变（研究稿：Kokkos 的价值在于性能可移植 ✅，但具体收益需实测）⇒ 只报实测数字（01 篇 §9 第 6 条），不报目标值。
- **工作量指标（FLOPs / 迭代次数）不进 ABI**（Q-09）⇒ 只进基准报告。

---

## 5. 失败语义（`XmStatus`）

> 纪律：**失败不写出参**（22 篇 §3.1）；`XM_OVERFLOW` 写需求数并可写前缀。

| 情形 | 返回 | 出参 | 备注 |
|---|---|---|---|
| 无 GPU 设备 | `XM_OK` | 写结果 + `flags \|= FALLBACK_CPU` | **不是失败**（透明回退，§4.4）|
| `requireDevice = 1` 且无设备 | `XM_UNSUPPORTED` | 全不写 | 调用方明确要求"必须在 GPU 上" |
| 精度自检失败且 `requireFullPrecision = 1` | `XM_UNSUPPORTED` | 全不写 | 不允许降精度出结果（§4.2）|
| 精度自检失败且未要求 | `XM_OK` | 写结果 + `flags \|= REDUCED_PRECISION` + 诊断 | 诚实标注降精度 |
| 策略参数非法（`batchSize` 非法 / `count < 0`）| `XM_BAD_PARAM` | 全不写 | |
| 设备内存分配失败 | `XM_OOM` | 全不写 | FATAL（与数值失效严格分开）|
| 设备丢失 / 上下文失效（驱动级错误）| `XM_GPU_DEVICE_LOST`（本层段内码）| 全不写 | 段内码在公共头定义，编号永不复用（01 篇 §6）|
| 归约的输入缓冲为空（`count == 0`）| `XM_OK` | 写**单位元**（sum = 0 / min = +inf / max = −inf）| 空归约的语义必须明确，不得崩溃（21 篇 §8.1）|
| 骨架期未实现 | `XM_NOT_IMPLEMENTED` | 全不写 | 绝不返回 OK |

### 5.1 事务边界

1. **回退判定在资源分配之前** ⇒ 失败时无残留资源。
2. **归约是一次性产出**：`result` / `err` / `info` 要么全写、要么全不写。
3. **上下文销毁必须等待在途工作完成** ⇒ 销毁前隐式同步（否则是使用后释放）。
4. **无全局状态**：所有状态挂在上下文对象上 ⇒ 可并发使用**不同**上下文。

---

### 5.2 文档不再承诺（原句保留）

> 纪律：01 篇 §9 第 1 / 2 条（未落地的承诺原句入正文；撤销用抬头块并保留原文）。

- 「GPU 路径与 CPU 路径逐位一致」——**文档不再承诺**（D-07；§4.5）。
- 「GPU 路径纳入 03 篇 §6 的位级可复现承诺」——**文档不再承诺**（D-07 明确排除）。
- 「GPU 端 FMA 可关闭以对齐 CPU 尾数」——**文档不再承诺**（GPU 端 FMA 不可关 ✅）。
- 「GPU 结果的误差界由 GPU 自身给出」——**文档不再承诺**（GPU 后端默认不做正确舍入 ✅；改由 CPU oracle 反查，§4.3）。
- 「补偿归约可使 GPU 与 CPU 的 Kahan 结果逐位相同」——**文档不再承诺**（§4.5）。
- 「TF32 等降精度模式在调用方显式请求时可用」——**文档不再承诺**（§4.2：默认禁用；自检失败即降级或失败）。

---

## 6. 验收锚点（`tests/Unit/Gpu/`）

1. **非确定性标注三落点齐备**：① 每个 GPU 公共函数的 `XmGpuResultInfo.flags` 默认含 `XM_GPU_FLAG_NON_DETERMINISTIC`；② 每个 GPU 公共函数的 `@warning` 含"非确定性路径"字样（lint 断言）；③ 每个 GPU 基准名含 `gpu-nd` 且报告头部含"非确定性路径"字样。
2. **精度自检**：上下文创建后 `XmGpu_PrecisionStatus.effective == XM_GPU_PREC_FULL` ⇒ `verified == 1`；若设备强制降精度 ⇒ `reducedPrecisionForced == 1` 且 `effective != FULL`（**断言这一情形被正确检出，而不是被静默通过**）。
3. **降精度不出未标注结果**：任何 `effective != FULL` 的执行，其结果必带 `XM_GPU_FLAG_REDUCED_PRECISION`；或按 `requireFullPrecision` 返回 `XM_UNSUPPORTED` ⇒ **两种处置都必须被覆盖**。
4. **oracle 门禁分档**：随机 + 边界输入下，GPU 结果与 CPU 参考的相对误差满足 §4.3 的分档判据；`n <= 1e3` 的样例满足 8 ulp。
5. **系统性偏差检查**：在 N ≥ 1e4 个随机输入上，`|mean(rel_err)| <= 4·std/sqrt(N)`（否则判红）。
6. **回退等价**：同一输入在"有 GPU"与"无 GPU（模拟）"两条路径下，结果**满足同一份误差界契约**（不是逐位相等；逐位相等**不**作为断言）。
7. **回退不改调用方代码**：无 GPU 时调用方代码路径与有 GPU 时**完全相同**（同一入口、同一签名）。
8. **零 GPU 依赖**：`nobackend` 构型下链接产物**不含**任何 GPU 运行时（以链接依赖清单断言）。
9. **回退有诊断**：无 GPU 执行时诊断计数 +1（可断言）。
10. **归约顺序可声明**：三种 `reduceOrder` 下结果**可以不同**（断言不要求相等），但每种模式下**求和顺序是确定的**（同一模式 + 同一输入重复 100 次 ⇒ 逐位相同）。
11. **可复现条件表**：在"同设备 + 同驱动 + 同库版本 + 同归约顺序 + 同批大小"下重复 100 次 ⇒ 逐位相同；**改变批大小后不要求相同**（该断言不得写成"必须相同"）。
12. **空归约语义**：`count == 0` 时 sum = 0、min = +inf、max = −inf，且不崩溃（21 篇 §8.1）。
13. **显存不足** ⇒ `XM_OOM` 且不写出参。
14. **设备丢失** ⇒ `XM_GPU_DEVICE_LOST` 且不写出参（不返回 `XM_OK` 伪装成功）。
15. **工作量指标不进 ABI**：ABI 快照中**不出现** FLOPs / 迭代次数字段（门禁 G5 断言）。

---

### 6.1 与上位文档的待澄清项（只报告，不自行修改上位文档）

**（a）需登记到 24 篇 §3 的"向下但跨层"新例外**（由负责人登记，本篇不自行修改 24 篇）：

| 候选例外 | 从 | 到 | 理由 | 优先级 |
|---|---|---|---|---|
| CPU oracle 使用认证后端 | `Gpu/` | `Verify/` | 若 oracle 判据改用球 / 区间认证（16 篇）⇒ 产生跨层调用 | **可选**（默认用 f64 CPU 参考实现，不需要该例外）|

> 已登记的例外（`Stats/ → Special/Gamma`、`Autodiff/ → Special/`、`Geometry/ → Verify/`、`Numeric/ → Numeric/Interpolation`）与本篇无关。
> 另注：本层的**默认**路径**不产生**新的跨层例外（L3 / L7 的核代码归属各自层，本层只被向下依赖）。

**（b）与上位文档的冲突 / 待澄清项**：

1. **D-07 的"不纳入位级可复现承诺"与 03 篇 §6.1 的承诺文本**——03 篇 §6.1 的承诺句未显式排除 GPU 路径；本篇 §4.1 / §4.5 给出了"GPU 上能做到的最强保证"（同设备 + 同驱动 + 同库版本 + 同归约顺序 + 同批大小 ⇒ 逐位一致）⇒ 建议在 03 篇 §6.1 的"**不承诺**"清单中补一条"GPU 路径不在承诺范围内（D-07）"，本篇不自行修改 03 篇。
2. **TF32 自检的 API 细节**——研究稿把 cuBLAS 的 TF32 开关标为"**未直接验证**"⚠️ ⇒ 本篇只写行为要求（默认关 + 查实际生效模式 + 断言，§4.2），**不写具体 API 名**；实现阶段需补验证并回填本篇（登记为待办，关联 `// FIXME(#编号):` 纪律）。
3. **回退的"语义等价"与 03 篇 §6.1 的措辞**——本篇 §4.4 明确"语义等价 = 契约等价，**不是**数值相等"；但 03 篇 §6.1 的"不承诺"清单只列了构建配置 / `long double` / 外部库三项，未列"设备差异"⇒ 建议补一条（供负责人裁定）。
4. **`XM_GPU_DEVICE_LOST` 的段号与字面名**——属横切-G 模块段，编号永不复用（01 篇 §6），需与 L0-Core 的状态码表对齐。
5. **GPU 核代码的层归属**——本篇 §1.3 裁定"L3 / L7 的核代码归属各自层"⇒ 需负责人确认 24 篇 §2 的依赖面表是否要补"L3 / L6 / L7 可向下依赖 `Gpu/`"这一行（当前 24 篇 §2 只写了 `Gpu/` 自身的依赖面，未写反向使用）。

---

## 7. 实现状态与实测读数（2026-10-25 · W-GPU 交卷）

> 纪律：01 篇 §9 第 4/5/6/8 条（实测先写口径再写数字；阴性结论也占一节；
> 未覆盖范围逐条列出）。**本节只更新实现状态，不改本篇的设计裁定。**

### 7.1 已落地（口径：CPU 参考后端；**本机构型无 GPU、无 CUDA、无 cuBLAS**）

| 能力 | 落点 | 实测读数 |
|---|---|---|
| 能力探测（**假阳性防线**） | `XmGpu_Capabilities` / `XmGpu_DeviceCount` / `XmGpu_DeviceInfo` | 无 GPU 构型下 `hasGpuBackend == 0`、`deviceCount == 0`、后端位掩码只含 CPU 参考后端位（**在册断言**）|
| 上下文生命周期（显式创建 / 销毁） | `XmGpu_ContextCreate` / `XmGpu_ContextDestroy` | 默认设备上下文创建成功；点名不存在的设备 ⇒ `XM_UNSUPPORTED`（**不回退**）；句柄分配失败 ⇒ `XM_OOM`（**头已登记**，失败**不写** `out`）|
| 精度自检（查**实际生效**模式） | `XmGpu_PrecisionStatus` | CPU 参考后端：`effective == FULL`、`mantissaBits == 53`、`verified == 1` |
| 归约核（sum / min / max / norm2 / mean） | `XmGpu_Reduce*` | 三种结合序均与**独立朴素参照**（`long double` 累加）对拍通过；偏差落在**自报误差界**之内 |
| 批处理核（两段式容量契约） | `XmGpu_BatchAskCapacity` / `XmGpu_BatchApply` | 容量不足 ⇒ `XM_OVERFLOW` 且**写出需求数**（E1）|
| CPU oracle 反查 | `XmGpu_OracleCheck` | 偏差在分档阈值内；**同源 ⇒ `sameSource == 1`**（判别力有限，已如实标注）|
| 透明回退标注 | `XmGpuResultInfo` | 回退时 `backend == CPU_REF` 且 `FALLBACK_CPU` 在位 |

- **断言口径**：套件 `Gpu`（`tests/Unit/Gpu/TestGpu.cpp`）**在册断言 470 条、失败 0 条**
  （合入前用**独立 harness** 编译并运行**同一个 TU**——`tests/CMakeLists.txt` 与
  `tests/Unit/Main.cpp` 是**负责人的中心登记表**，组员不碰 ⇒ 登记动作见交卷报告 §6）。
- **归约核按「是否做算术」拆成两个核**：`XmGpu_ReduceCore`（sum / norm2 / mean —— **做算术**
  ⇒ 上溢时 `XM_NUMERIC`）与 `XmGpu_ReduceExtremumCore`（min / max —— **只挑一个已有的输入值**
  ⇒ 误差恒 0、`XM_CERT_EXACT`、**永不可达 `XM_NUMERIC`**）。⇒ 公共头**只**给算术族登记
  `XM_NUMERIC`：**登记一个到不了的码 = 谎报可达性**（retvallist 反向判据：登记的码集必须
  与实现可达集一致）。拆核是让这条成立的**唯一**办法——静态分析按**函数名**解析被调函数并
  取码集**并集**，共用一个核 ⇒ 核内所有码会被传播给每个公共入口。
- **构建口径**：`cmake --preset dev`（GCC 15.2.0 / CMake 4.2.3），**并发上限 `-j 2`**
  （本机为多项目共用机）；`xmath_gpu` 目标 **warning 0**（`-Werror`）。

### 7.2 本版**仍不承诺**（原句保留）

- 「GPU 路径与 CPU 路径逐位一致」——**文档不再承诺**（D-07；§4.5）。
- 「GPU 路径纳入 03 篇 §6 的位级可复现承诺」——**文档不再承诺**（D-07 明确排除）。
- 「GPU 端 FMA 可关闭以对齐 CPU 尾数」——**文档不再承诺**（GPU 端 FMA 不可关 ✅）。
- 「GPU 结果的误差界由 GPU 自身给出」——**文档不再承诺**（GPU 后端默认不做正确舍入 ✅；改由 CPU oracle 反查，§4.3）。
- 「补偿归约可使 GPU 与 CPU 的 Kahan 结果逐位相同」——**文档不再承诺**（§4.5）。
- 「TF32 等降精度模式在调用方显式请求时可用」——**文档不再承诺**（§4.2：默认禁用；自检失败即降级或失败）。
- ★ **新增（2026-10-25）**：「**本构建提供 GPU 加速**」——**文档不再承诺**：
  本版**未实现任何 GPU 后端** ⇒ 能力探测在任何构型下都**如实报「无 GPU 后端」**
  ⇒ **CPU 参考后端不是 GPU 加速**，不得被表述为「GPU 加速已实现」。

### 7.3 未覆盖范围（逐条）

| 未覆盖项 | 原因 |
|---|---|
| CUDA / cuBLAS / Kokkos 后端（设备枚举、核启动、显存分配、搬运） | 本机**无 CUDA**；本波范围是**设备抽象与诚实契约面**，不是 GPU 加速实现（17 篇 §1.2 不自研 GPU 内核）|
| 主机 ↔ 设备**显式搬运**（§1.1 第 1 条的后半） | 本版**无设备内存** ⇒ 搬运**语义上无对象**；留待 GPU 后端落地时按 §4.7 补 |
| `XM_GPU_DEVICE_LOST` 的可达路径 | 本版**无驱动** ⇒ 该码**只占号**（段内编号空间），**未在任何 `@retval` 中登记为承诺** |
| `XM_GPU_FLAG_REDUCED_PRECISION` 的可达路径 | 本版**无降精度模式** ⇒ `effective` 恒为 `FULL` ⇒ 该分支**不可达**（已如实登记）|
| GPU 路径的**性能与加速比** | 无 GPU 可测；§4.8 明写**不承诺加速比** |
| `n > 1e6` 档的「逐块误差不随块数线性增长」专项判据 | 本版只实现系统性偏差子检查（`\|mean(rel)\| ≤ 4·std/sqrt(N)`），线性增长专项判据未实现 |
| 基准（`gpu-nd` 命名 + 报告头标注） | `bench/` **不是本层路权**（W-BENCH 波次负责）|

### 7.4 落地时对本篇提案的**收窄**（待负责人裁定）

| # | 提案位置 | 收窄内容 | 理由 |
|---|---|---|---|
| R-1 | §2.3 `XmGpuResultInfo` 同时含 `err` 字段与 §2.5 的独立 `XmErrBound* err` 出参 | 实现**只保留独立出参**，`XmGpuResultInfo` 不含 `err` | 两份副本一旦不一致就无法判读（03 篇 §3.1：误差界是**一个**上界）|
| R-2 | §2.3「`XM_GPU_FLAG_NON_DETERMINISTIC` **默认置位**」 | 实现改为**按实际路径置位**：GPU 路径置位；CPU 参考后端**不置位**（另置 `FALLBACK_CPU` 与 `REPRODUCIBLE`） | CPU 参考后端**逐位可复现** ⇒ 恒置该位等于**谎报路径属性**（本波诚实性底座）|
| R-3 | §2.5 归约入口签名（6 参） | 实现沿用该签名（`policy, values, count, result, err, info`） | 与本篇提案一致；但**超过 22 篇 §3 的「参数 ≤ 5 个」**，待负责人裁定是否改为选项结构体 |
| R-4 | §2.2 `batchSize <= 0` 由实现选取 与 §5「`batchSize` 非法」 | 实现取：`batchSize == 0` ⇒ 由实现选取（固定 **1024**）；`batchSize < 0` ⇒ `XM_BAD_PARAM` | 本篇两处表述不一致，实现取**可判定的**一种并写明 |
| R-5 | §6 锚点 1「flags **默认**含 `NON_DETERMINISTIC`」 | 随 R-2 同步修订 | 同 R-2 |


