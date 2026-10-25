# XMath — Python `ctypes` 绑定层（零第三方依赖）

> 身份：**L11 数值平台**的**语言绑定**面。落在 `tools/python/`，**不进公共 ABI**。
> 依据：28 篇 **Q-01 裁定**（2026-10-23）——**不引入绑定框架**（pybind11 / nanobind /
> Cython 全是第三方依赖 ⇒ 违反 ADR-3「零强制外部依赖」与 AGENTS.md 的依赖禁令），
> 改为**零依赖的 `ctypes` 绑定层**（纯 Python 标准库，直接消费**已冻结的 C ABI**）。

---

## 1. 它是什么 / 不是什么

| 是 | 不是 |
|---|---|
| 一个**纯标准库**的 `ctypes` 绑定层 | 一个绑定框架（无 pybind11 / nanobind / Cython） |
| 一个**已冻结 C ABI 的消费者**（只绑 `include/XMath/**` 的既有入口） | 一个**新增**公共 API 的地方（**不新增、不改签名、不暴露私有符号**） |
| 落在 `tools/python/` 的**工具侧**设施 | 进入 `install(TARGETS ...)` 导出面的库产物 |
| 把 `XmStatus` / `XmErrBound` / `XmCert` **如实**映射到 Python | 把数值契约"翻译"成另一套语义 |

> ⚠ **零第三方依赖**：`tools/python/**` 下的 `.py` 文件**只 import 标准库**
> （`ctypes` / `enum` / `decimal` / `argparse` / `os` / `sys` / `platform` …）。
> **代码里没有 `import numpy`**；numpy 只出现在本文第 6 节的**可选互操作**说明里。

---

## 2. 快速上手

```python
import sys
sys.path.insert(0, "<仓库根>/tools/python")
import xmath

value, err, cert = xmath.gamma(5.0)
print(value)              # 24.0
print(err.abs, err.rel)   # 0.0 0.0（Γ(5)=24 精确可表示 ⇒ 库声明为精确）
print(cert)               # Cert.UNVERIFIED（该入口不产出 XmCert ⇒ 如实报默认态）
```

自检（**零第三方依赖**，退出码 0 = 全绿）：

```bash
cd <仓库根>
python3 tools/python/selfcheck.py          # 跑断言 + 自报覆盖范围
python3 tools/python/selfcheck.py --list   # 只打印覆盖清单（已覆盖 / 未覆盖）
```

---

## 3. 怎么加载共享库（查找顺序 + 可覆盖的环境变量）

### 3.1 查找顺序（**逐条可查**，加载失败时错误信息会原样列出）

1. `load_library(path)` 的显式 `path` 参数（若调用方用了）；
2. 环境变量 **`XMATH_LIBRARY`** = 共享库的完整路径（**最高优先级的环境变量**）；
3. 环境变量 **`XMATH_LIBRARY_DIR`** = 共享库搜索目录（在该目录里按平台文件名找）；
4. 仓库内 `build/shared` → `build/dev` → `build/release` → `build/base` → `build/`；
5. 当前工作目录；
6. 系统库搜索路径（`ctypes.util.find_library("xmath")`）。

平台文件名：Linux `libxmath.so` / `libxmath.so.0` / `libxmath.so.0.1`；
macOS `libxmath.dylib` / `libxmath.so`；Windows `xmath.dll` / `libxmath.dll` / `xmath.pyd`。

```bash
export XMATH_LIBRARY=/path/to/libxmath.so     # 或
export XMATH_LIBRARY_DIR=/path/to/dir
```

### 3.2 ⚠ 本仓当前**没有共享库目标** ⇒ 需要先造一个

本仓的构建体系（`cmake/XMathLayers.cmake`）是**每层一个 STATIC 归档**
（`libxmath_core.a` / `libxmath_special.a` …），而 **`ctypes` 只能加载动态库**
⇒ 本仓**默认没有**可加载的对象。

`tools/python/build_shared.py` 是为此准备的桥接脚本（**不修改仓库任何被跟踪文件**，
产物全部落在 `build/` 下）：

```bash
cd <仓库根>
python3 tools/python/build_shared.py          # 默认 --jobs 2
# 产出：<仓库根>/build/shared/libxmath.so
```

它的做法与理由：

* 顶层 `CMakeLists.txt` 设了 `CMAKE_CXX_VISIBILITY_PRESET hidden` ⇒ 公共头的 `Xm*`
  符号在目标文件里是 `STV_HIDDEN` ⇒ **直接链成 `.so` 不会被导出**
  （实测：版本脚本与 `objcopy --globalize-symbol` **都无法**提升隐藏符号的可见性）；
* ⇒ 脚本用 `-include <强制包含头>` 把 `#pragma GCC visibility push(default)` 注入
  每个 TU，**重新编译**一次（在独立目录 `build/shared`），再把层归档用
  `-Wl,--whole-archive` 链成共享库；
* 链接时用版本脚本 `{ global: Xm*; local: *; }` 把导出面**收窄回冻结的 C ABI**
  （C++ 内部符号在 `namespace xm` 里，mangled 名以 `_Z` 开头 ⇒ 天然落在 `local` 侧）；
* ⚠ **该 pragma 只改符号可见性，不改任何数值语义** —— 浮点旗串仍由本仓
  `CMakeLists.txt` 决定（`-ffp-contract=off` / `-fno-fast-math` / `-msse2 -mfpmath=sse`
  等），脚本**不新增、不覆盖**任何浮点旗 ⇒ 03 篇 §6 的位级可复现承诺不受影响。

> **这是权宜之计，不是终态。** 终态应是 CMake 侧有一个 `XM_BUILD_SHARED` 选项
> （属 `cmake/**` = 负责人路权）⇒ 已写进交卷报告的「请求负责人代改」。

### 3.3 三平台的用法

| 平台 | 步骤 |
|---|---|
| **Linux** | `python3 tools/python/build_shared.py` ⇒ `export XMATH_LIBRARY=<仓库根>/build/shared/libxmath.so` |
| **macOS** | 同上，产物名 `libxmath.dylib`；本仓的构建脚本按 POSIX 编写，macOS 上需自行用 `clang++` 复现 `-include` + `--whole-archive` + 版本脚本三步（脚本已把旗串写死在代码里，可直接照抄） |
| **Windows** | 本仓的 CMake 构建在本机不可用（Windows 侧无工具链）⇒ 需在 WSL/Linux 侧造出 `.so` 后**不能**在 Windows 直接加载（不同 ABI）；Windows 上的做法是用 MSVC 生成 `xmath.dll`（导出面需 `__declspec(dllexport)`，**公共头目前没有这层标注** ⇒ 见「请求负责人代改」） |

---

## 4. 类型映射

| C ABI | Python | 说明 |
|---|---|---|
| `XmStatus`（`int32`） | **每个状态码一个异常类**（`XmBadParamError` / `XmDomainError` / `XmOverflowError` / `XmUnsupportedError` / …），基类 `XmError` | `XM_OK` **不抛**；异常携带 `.status` / `.text` / `.severity` / `.segment` / `.number` ⇒ 既可按类型捕获，也可按数值判码（22 篇 §3.1 的"判码在前"义务可执行） |
| `XmErrBound`（两个 `double`） | `ErrBound`（**只读**视图，暴露 `.abs` / `.rel`） | 另提供 `.effective(value)`：按 **D-22** 取宽松者 `max(abs, rel·|值|)`（**不是**加法式）；`.is_exact` 表示"库声明为精确" |
| `XmCert`（四态） | `Cert`（`enum.IntEnum`）：`EXACT=0` / `BOUNDED=1` / `UNVERIFIED=2` / `INCONCLUSIVE=3` | 成员值与 C 侧**逐位一致** |
| `XmDType` | `DType`（常量类） | `INVALID=5` 是**非法哨兵**，公共面任何入口都不接受 |
| `XmArrayView` / `XmBindingLease` / `XmMatrixView` / `XmPlatformCaps` / `XmMathConst` / `XmBuildInfo` | `ctypes.Structure`（**自然对齐，不设 `_pack_`**） | 字段顺序与公共头**逐字同序**（含尾部 `reserved[]` 固定 `sizeof`） |
| `XmBigInt` / `XmRational`（不透明句柄） | `ctypes.c_void_p` | 句柄**必须显式释放**（`bigint_release` / `rational_release`）⇒ 公共面是 POD、无析构 |

**数值函数的返回值**：`(value, err_bound, cert)` 三元组（可解包，也有具名属性
`.value` / `.err` / `.cert`）。

> ⚠ **`cert` 的来源必须诚实**：本层绑定的入口**均不产出** `XmCert` 出参 ⇒ 绑定层
> 对它们**如实返回 `Cert.UNVERIFIED`**（03 篇 §4：UNVERIFIED 是"普通浮点路径的
> 默认态（无可认证依据）"）⇒ **不**由误差界反推 `EXACT`（那会是自己发明契约）。

---

## 5. C-09 语义接缝（三条，各有断言）

28 篇 Q-01 把 C-09 的接缝**写死**：只读借用走指针（零拷贝）/ 值语义副本走数组拷贝 /
**写入请求恒被拒**。

| # | 语义 | API | 自检断言 |
|---|---|---|---|
| ① | **只读借用 = 零拷贝** | `lease_readonly(view)` | 产出视图的**元素基址落在源缓冲区间内**（且与源视图同址）⇒ 零拷贝的**可判定证据**，不是"相信文档" |
| ② | **值语义 = 数组副本** | `value_copy(view)` | 改动副本后**源缓冲逐字节未变**；副本按位精确 ⇒ 误差界恒为 `{0,0}` |
| ③ | **写入请求恒被拒** | `request_write(lease)` | 绑定层**抛** `WriteRequestRejected`；底层 C 入口返回 `XM_UNSUPPORTED` |

合法写路径只有一条：先 `value_copy()` 取副本，再在副本上写（**不回流**到库内存）。

---

## 6. 两段式（Ask）模式

公共头的两段式入口形如 `F(..., buf, cap, len*)`。`tools/python/xmath/functional.py`
把它包成 **"查容量 → 分配 → 填充"** 的 Pythonic helper，`XM_OVERFLOW` **自动扩容重试**。

**实测口径**（`XmBigInt_ToStr` 为例，本仓 dev 构型）：

| 情形 | 返回 | `*len` | `buf` |
|---|---|---|---|
| `cap == 0`（容量查询） | `XM_OK` | **需求长度** | **不写任何字节** |
| `0 < cap < 需求` | `XM_OVERFLOW` | **需求长度**（22 篇 §3.1 的 E1） | 内容**不作保证**（本构型实测**未写**） |
| `cap >= 需求` | `XM_OK` | **实际写入的字符数** | 写入 `len` 个字节（**不写**结尾 `'\0'`） |

```python
h = xmath.bigint_from_i64(-1234567890123456789)
xmath.bigint_to_str(h)                      # '-1234567890123456789'
res = xmath.bigint_to_str_detailed(h, initial_cap=1)   # 故意把容量调小
res.diagnostics.overflow_retries            # 1  ⇒ 自动扩容重试被真实触发
res.diagnostics.prefix_discarded            # True ⇒ 溢出那次的前缀被如实暴露并丢弃
xmath.bigint_release(h)
```

> ⚠ **前缀事实如实暴露**：E1 允许库在溢出时写入 `min(cap, 需求)` 个前缀字节，但
> **调用方不得依赖其内容** ⇒ helper **每次尝试都重新分配缓冲**，溢出那次的缓冲
> 直接丢弃 ⇒ 返回的字节**只来自写满字节的那一次**。`prefix_discarded` 如实告知
> 是否发生过这件事。

---

## 7. 已覆盖能力表

**口径**（严格）= 「绑定层暴露了入口」**且**「自检里对该入口有断言」。
「已绑但本波未逐条断言」的入口**单列在下面**，**不计入已覆盖**。

| 口径 | 数量 |
|---|---|
| 已绑入口总数（`_core._SIGNATURES`） | **64** |
| **已覆盖**（已绑 **且** 有断言） | **20** |
| 已绑但本波未逐条断言 | **44** |
| 未覆盖项（逐条带理由，见第 8 节） | **18** 条 |

> ⚠ 下面的族表列出的是**全部已绑**入口（按族分组）；**是否计入「已覆盖」**以
> 「已绑但未逐条断言」清单为准 ⇒ **两表相加恒等于已绑总数**（自检 G5 逐条核对，
> 清单不会与代码漂移）。

| 族 | 已绑入口数 | 本波有断言的入口 |
|---|---|---|
| Core/Status | 4 | `XmStatus_Text`（经异常文本） |
| Core/Version | 2 | `XmVersion_Ask`、`XmVersion_AskBuild` |
| Platform/Capability | 2 | `XmPlatform_Capabilities` |
| Platform/Array | 14 | `MakeArrayView`、`ArrayBytes`、`ArrayElementCount` |
| Platform/Binding | 4 | **全部 4 个**（C-09 三条接缝） |
| Linalg/Matrix | 7 | 无（**已绑但本波未断言**） |
| Special/Elementary | 12 | 无（已绑未断言） |
| Special/ErrorFunction | 4 | `XmSpecial_Erf` |
| Special/Gamma | 4 | `XmSpecial_Gamma` |
| Special/Zeta | 2 | `XmSpecial_Zeta` |
| Special/Constants | 3 | `XmSpecial_ConstPi`（ζ(2) 参考值的来源） |
| Arith/BigInt | 3 | **全部 3 个**（两段式往返） |
| Arith/Rational | 3 | 无（已绑未断言） |

**逐条清单**（入口名级）见 `python3 tools/python/selfcheck.py --list`，其真值源是
`tools/python/xmath/coverage.py`（自检会逐条核对清单与代码**不漂移**）。

---

## 8. 未覆盖清单（逐条 + 理由）

`python3 tools/python/selfcheck.py --list` 打印完整版（18 条），摘要：

| 未覆盖项 | 理由 |
|---|---|
| **矩阵-向量乘 / 矩阵-矩阵乘** | **公共 ABI 里没有这两个入口**（实测 grep `include/XMath/Linalg/**`：无 `MatVec` / `MatMul`）⇒ 绑定层**不得自造入口**（Q-01：只消费已冻结的 C ABI） |
| L4 稀疏 / L5 优化 / L6 数值 / L8 统计 / L9 自微分 / L10 几何 | **取舍**：本波优先保证「已绑族的正确性」；且这些族多为**请求/报告复合结构**，绑定需另行设计复合出参的读回语义 |
| L2 符号代数 | **取舍**：表达式句柄的生命周期（需显式释放）尚未在绑定层设计 |
| 横切-V 可验证计算 | **取舍**：该族用 `XmCertResult` **复合出参**（03 篇 §8 范式 9）⇒ 需「要么全写、要么全不写」的绑定语义 |
| 横切-G GPU | **取舍**：本机无 CUDA ⇒ 能力位恒为 0 |
| Platform/Serialize / Buffer / Interop | **取舍**：字节流编解码、引用计数三元组、外部缓冲交入的寿命约定尚未在绑定层设计 |
| 精确算术族的**完整算术** | **取舍**：本波只绑了「两段式转串 + 构造 + 释放」这条完整往返 |
| L 档（long double）入口 | **不适用**：Q-04 裁定 L 档暂不公开为独立 ABI 入口 ⇒ 公共面本就没有 |
| `XmCert` 的**真实**状态 | **不适用**：已绑入口均不产出 `XmCert` ⇒ 如实返回 `UNVERIFIED` |
| numpy 互操作 | **明确不做**：代码零第三方依赖；numpy 只作为本文第 9 节的可选说明 |
| 打包 / 安装 / wheel | **不属本层**：本层不进 `install(TARGETS ...)` 导出面 |

---

## 9. 已知限制（如实写明）

### 9.1 `ctypes` 本身的限制（**不是**本绑定层能修的）

| 限制 | 后果 | 本层的缓解 |
|---|---|---|
| **无自动参数校验** | 传错类型/个数 ⇒ `ctypes` 的 `TypeError`（不是 `XM_BAD_PARAM`） | 每个入口的 `argtypes` **逐个显式声明**（含 `c_int32` / `c_size_t` / `c_void_p` …）⇒ 多数错型会被 `ctypes` 挡住；但**不做**值域校验 |
| **无类型提示** | 没有 `.pyi` / 类型标注 ⇒ IDE 无补全、无静态检查 | 公开 API 的 docstring 写明参数与返回三元组；`xmath/__init__.py` 显式导出全部名字 |
| **无 GIL 释放** | 每次进入 C 入口都**持有 GIL** ⇒ 长时间调用**阻塞**其它 Python 线程；多线程调用**不并行** | 本层**不提供**并行/线程池封装；长任务请用 `multiprocessing`，或等公共面提供释放 GIL 的包装 |
| **无内联函数** | 每次调用都经一次 FFI 往返（~百纳秒级开销） | 热路径请批量调用（视图类操作零拷贝，摊薄开销） |
| **无 RAII** | 句柄（`XmBigInt` / `XmRational`）**必须显式释放** ⇒ 忘记即泄漏 | 提供 `bigint_release` / `rational_release`；本波自检未覆盖"忘记释放"路径 |
| **无异常安全边界** | Python 异常穿过 C ABI ⇒ 未定义行为 | 本层**从不**在 C 回调里抛异常；异常只在 C 返回之后抛出 |

### 9.2 本绑定层的限制

* **导入期不加载共享库**（懒加载）⇒ `import xmath` 在没装库时**也成功** ⇒ 错误
  只在**第一次真正调用**时出现（此时错误信息是完整可操作的）。
* **`XmCert` 恒为 `UNVERIFIED`**（已绑入口不产出它）⇒ 调用方**不能**从本层拿到
  "可判定"结论。
* **`XmArrayView` 等结构体按自然对齐复刻** ⇒ 若将来公共头改布局，本层**必须**同步
  改（ABI 门禁 G5 会拦住公共头侧的漂移，但**不会**拦住本层的 Python 侧）。
* **`int64` 入参会被 `ctypes` 静默截断** ⇒ 本层在 Python 侧**先判**再传
  （`bigint_from_i64` / `rational_from_ints` 越界 ⇒ `ValueError`）。
* **`build_shared.py` 只在 POSIX 工具链下工作**（需 `cmake` + `g++`）⇒ Windows /
  macOS 需自行复现三步（见第 3.3 节）。
* **共享库由 `-include` 强制包含头产出** ⇒ 这是**权宜之计**（见 3.2 节末）⇒ 正式
  做法应是 CMake 的 `XM_BUILD_SHARED` 选项。

### 9.3 可选互操作（**代码里不依赖 numpy**）

想要 `numpy` 数组时，**由调用方**转换（本层不引入 numpy）：

```python
import numpy as np                       # ← 调用方的选择，不是本层的依赖
data, err, cert = xmath.gamma_f32(np.float32(5.0))
arr = np.frombuffer(bytes(xmath.value_copy(view)[0]), dtype=np.float64)
```

---

## 10. 与 C ABI 冻结的关系

* 本层**只消费** `include/XMath/**` 里**已冻结**的入口：**不新增、不改签名、
  不暴露私有符号** ⇒ **公共 ABI 零漂移**（本层不产出任何 ABI 符号）。
* 本层落在 `tools/python/`，**不参与** `install(TARGETS ...)` 导出 ⇒ 安装产物
  仍是 C++ 库本身。
* 符号缺失（某入口在某个构型里不存在）是**能力边界**，不是缺陷 ⇒ 加载时
  **一次性**报出缺失清单，缺失符号的调用给出**明确说明**的
  `XmSymbolMissingError`，而不是运行时的 `AttributeError: undefined symbol`。
* 本层的数值语义**一律引用 03 篇**：误差界按 **D-22** 取宽松者、失败不写出参
  （22 篇 §3.1）、NaN 入参判坏参数（03 篇 §5.1）、可判定性四态（03 篇 §4）。
* **容差来源**：自检的数值判据**不用**拍脑袋的 `1e-9`，而是用**库自己给出的
  `XmErrBound`**（D-22 口径）⇒ 容差来源 = 冻结契约本身（03 篇 §8 范式 8 的 `tolSrc`）。
