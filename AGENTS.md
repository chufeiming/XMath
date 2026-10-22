# AGENTS.md —— XMath 仓库内的智能体工作契约

> 本文件是**任何智能体或人在本仓工作时的行为契约**。它不重复设计文档，只规定**怎么工作**。
> 设计事实源是 `txt/XMath/`（00 篇为总纲，03 篇为数值契约，01/22 篇为工程与语言纪律）。

---

## 1. 动手之前必须读的六篇

| 篇 | 为什么必读 |
|---|---|
| `txt/XMath/00_总纲与架构设计.md` | 12 层堆栈、ADR、目录结构、API 双层 |
| `txt/XMath/01_工程与代码规范.md` | 门禁、注释范式、命名、文档纪律 11 条 |
| `txt/XMath/03_数值契约与精度策略.md` | **数值语义的一切**（误差界/可判定性/NaN 策略/确定性） |
| `txt/XMath/22_C++编码规范.md` | C++ 语言规则 + 数学库专属的浮点规则 |
| `txt/XMath/23_接口先行与公共头冻结计划.md` | 公共头冻结纪律（五件套） |
| 本层的设计稿 | 见 `txt/XMath/29` 的索引；**本层的事只在本层篇里定** |

⚠ **引用研究资料必须写「`01_研究/NN 篇 §x`」**（带目录前缀）——这是 ADR-10 的硬规矩。

---

## 2. 不可让渡的五条

1. **接口先行**：公共头先冻结并过 T0 契约断言，再填实现。骨架期未实现返回 `XM_NOT_IMPLEMENTED`，**绝不返回 OK**。
2. **数值契约不可自创**：精度、误差、可判定性、NaN/Inf 语义**一律引用 03 篇**，不得在层内另立一套。
3. **数值函数必须带 `XmErrBound` 出参**（03 篇 §8 范式 1）；判定类函数必须带 `XmCert`。
4. **失败不写出参**（22 篇 §3.1）：`XM_OVERFLOW` 写需求数并可写前缀；**其余失败一律不写**。
5. **诚实登记**：未落地的承诺**原句入正文**并注明"文档不再承诺"；阴性结论也占一节；自己的错误照样登记。

---

## 3. 代码落地纪律

- **盒式文件头**（01 篇 §3.1）：11 行固定字段，`*------*` 分隔；"说明"段写 2–3 段**为什么**，每段一个加粗论点 + 出处。
- **Doxygen 标签顺序固定**：`@brief → @param → @return → @retval → @note → @warning → @see`；公共 API 逐个标 `[STABLE]`/`[EVOLVING]`/`[INTERNAL]`；枚举每个值都要注释。
- **特殊标记**：`// TODO(name):` / `// FIXME(name):` / `// NOTE:` / `// PERF:` / `// HACK(#编号):` / `// CERT:` —— 每条必须带理由或编号。
- **命名**：`Xm` 类型前缀、`XM_` 宏前缀、`Xm<模块>_<动词><宾语>` C API、`xm::` 内部命名空间、PascalCase 文件与目录。
- **禁**：异常、RTTI、裸 `new/delete`、静态全局可变状态、浮点 `==` 作逻辑判断、`numeric_limits<T>::min()` 当哨兵、`pow(x, 整数)`、隐式窄化。
- **源文件必须逐个登记**进 `cmake/layers/<层>.cmake`（**禁 glob**）。

---

## 4. 路权与并行开发

- 每个工作流**独占**一批路径（`include/XMath/<Mod>/`、`src/<Mod>/`、`cmake/layers/<层>.cmake`、`tests/Unit/<Mod>/`、本层设计稿）。
- **不得修改**他组路权下的文件（连"顺手修个 typo"也不行）。
- 跨路权的需求 ⇒ 提给负责人裁定；**契约变更必须在定义方的路权内一次性改完**，不得在消费方打补丁。
- **并行构建目录必须隔离**（`build/r<轮次><分支>`），不得共用同一 `build/`。

---

## 5. 构建与门禁

```bash
# 目录口径的唯一真值源 = CMakePresets.json 的 binaryDir（dev ⇒ build/dev）
cmake --preset dev && cmake --build build/dev -j    # 零警告（-Werror）
ctest --test-dir build/dev --output-on-failure      # 全绿
python tools/verify.py --root .                    # 全部门禁
python tools/verify.py --list                      # 门禁清单（CMake 依赖其格式）
```

- ⚠ **别把构建目录写成 `build/`**：`dev` 预设的 `binaryDir` 是 `build/dev`。写成 `build/` 会得到「configure 报 OK、随后 build 报 *not a CMake build directory*」的假象（2026-10-22 实测）。`tools/build_wsl.sh` 已改为**从 `CMakePresets.json` 读目录口径**，并在 configure 后强制校验 `CMakeCache.txt` 确实落在目标目录。
- ⚠ **本机 Windows PATH 上没有 cmake / g++**；完整工具链在 **WSL**（GCC 15 / CMake 4.x / Ninja）。PowerShell→WSL 传参有引号陷阱 ⇒ **把逻辑写成仓库内脚本**（`tools/build_wsl.sh`）再 `wsl -d <发行版> -- bash /mnt/e/MiniMax/XMath/tools/build_wsl.sh`。
- ⚠ **并行时构建目录必须隔离**：给脚本显式传 `BUILD_DIR`（如 `BUILD_DIR=/mnt/e/MiniMax/XMath/build/r3-w5`）⇒ 脚本会走「直接 configure 到该目录」而不是 `cmake --preset`（预设目录是固定的，走预设会让 configure 与 build 分家）。
- **退出码 `2` = SKIPPED，绝不等于通过**（01 篇 §9 第 11 条）。
- 改门禁阈值是**受审计的变更**（写明理由与旧值），不是"调到不红为止"。

---

## 6. 提交纪律

- **禁 `git add -A`**：必须按显式路径添加。
- 提交信息：`<type>(<scope>): <主题>`，`type ∈ {feat, fix, docs, refactor, perf, test, build, ci, chore}`，`scope` 用层名（`l7-special` / `core` …）。
- 临时文件落 `%TEMP%`；一次性脚本**不进仓**。
- 每个 PR 必须能回答三问：**改了什么契约？断言在哪？为什么这样是对的？**

---

## 7. 报数纪律

- **报实测数字，不报目标值**（18 篇的门槛值已标注来源等级：`有来源` / `工程估算`）。
- **先写口径，再写数字**；交代"为什么不用另一种口径"。
- **阴性结论也要报**："查过了，确认干净"必须与"没人查过"可区分。
- 未覆盖范围**逐条列出**。

---

## 8. 禁止事项

- 禁止 `Set-Content` 之类方式改源码（毁行尾与编码）；文本编辑走原子写。
- 禁止在仓库根散落 `build-*` 目录（构建产物一律收敛到 `build/` 下）。
- 禁止把"未来可能支持"当承诺写进文档。
- 禁止引入第三方依赖（除 CMake 已配置的 GoogleTest，且不得用它替代自研框架）。
- 禁止在设计文档里编造论文标题、作者、DOI 或版本号；不确定就标"未直接验证"。
