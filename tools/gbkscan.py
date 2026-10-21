#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/gbkscan.py
模块:   门禁 G3（门禁工具自身的编码可打印性）
职责:   扫 tools/**/*.py 的 print 字面量，命中 GBK 不可编码字符即判红
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **这道门禁不是形式主义，它是防"门禁自己在管道下崩掉"的。**
   ctest 以**管道**跑门禁 ⇒ stdout 不是控制台 ⇒ Python 用**区域编码**写
   （本机 Windows 为 gbk）⇒ 任何 print 字面量里的 `⇒`(U+21D2) / `⚠`(U+26A0)
   / `✗`(U+2717) 会抛 UnicodeEncodeError，**把整个门禁直接崩掉**——不是判红，
   是进程死、退出码非 0、报告为空。崩在"有发现"的那一刻是最坏的一类失效。
   而 XMath 的门禁诊断文案**必然**含这类字符（设计资料与注释全是中文，
   规范里的箭头、警告标、勾叉都要用）⇒ 这道门禁防的就是这件事本身。

   判据口径：
     ① 用 **ast** 定位 print 类调用（print / sys.stdout.write / sys.stderr.write /
        日志方法），**不按行扫**——按行扫会把注释与 docstring 里的同款字符全扫成
        命中，而那些永远不会被打印，恒红噪音；
     ② 取字符串字面量的**原始源码片段**判定（不是解码后的值）：源码里写成
        `\u21d2` 是 ASCII，不判红——**这正是本门禁给出的规避手段之一**；
        若按解码后的值判，转义就判不出来了，规避手段形同虚设；
     ③ 报告只给**码位与字符名**，不给原字符：把 `⇒` 原样打进诊断，在 GBK 控制台
        上会当场崩掉本门禁（自己把自己弄崩，正是本门禁要防的事）。

   **抗 TOCTOU（rev2）**：门禁与并行组员同时跑在同一棵树上，组员删文件会让
   "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
   **门禁崩掉**（退出码非 0、无任何报告）。故读点统一走 tools/xmfs.py 的缓存
   （**只吞 FileNotFoundError**，权限/编码错误照旧抛出），消失的文件被记进
   台账并在汇总里报出来——本门禁尤其不能把"没扫到"说成"扫过且干净"。
依赖:   Python 3.8+（仅标准库 argparse/ast/os/sys/tempfile/unicodedata）
        + 同仓 tools/xmfs.py（抗 TOCTOU 读点基元，只用标准库）
导出:   CLI：gbkscan.py --root <源码根> [--selftest]
不变量: 1) 扫描面为空时退出码 2（未跑不等于通过）；2) 本门禁自身**永不自红**
        （诊断文案只用 GBK 可编码字符 + 码位）；3) 规避手段必须在报错里给出；
        4) 列举后文件消失 => 跳过该文件并计数，**不得崩**（其它 IO 错误照旧抛出）。
线程:   单线程（离线工具）
变更:
   2026-10-20  rev1  初版（门禁体系第一批骨架）。
   2026-10-21  rev2  读点统一走 tools/xmfs.py（抗 TOCTOU：文件消失即跳过并
                       计数、不崩）+ 端到端自测。
==============================================================================*/
"""

import argparse
import ast
import os
import sys
import tempfile
import unicodedata
from typing import List, NamedTuple, Optional, Sequence, Tuple

# dont_write_bytecode：门禁跑完不该在仓里落下 __pycache__（构建产物不入源码树）。
sys.dont_write_bytecode = True

# 共享的文件访问基元（读点缓存 + 消失文件台账）：只用标准库，是依赖图的叶子。
_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)
import xmfs  # noqa: E402  (路径已就位)

BAD_ENCODING = "gbk"          # 本机 Windows 区域编码；管道下 stdout 用它写


class Hit(NamedTuple):
    rel: str
    line: int
    chars: str      # 形如 "U+21D2 RIGHTWARDS DOUBLE ARROW"
    context: str    # 原始行（坏字符已替换成占位符）


def _is_print_like(node: ast.Call) -> bool:
    """该调用是否会把内容送到 stdout/stderr。"""
    func = node.func
    if isinstance(func, ast.Name):
        return func.id == "print"
    if isinstance(func, ast.Attribute):
        if func.attr == "write":
            base = func.value
            if isinstance(base, ast.Attribute) and base.attr in ("stdout", "stderr"):
                return True
            return False
        if func.attr in ("info", "warning", "error", "debug",
                         "critical", "exception"):
            return True
    return False


def _raw_segment(src: str, node: ast.AST) -> Optional[str]:
    """取节点的**原始源码片段**（未解码）。"""
    try:
        return ast.get_source_segment(src, node)
    except (ValueError, TypeError):
        return None


def _literal_texts(src: str, node: ast.AST) -> List[str]:
    """取该实参里所有**字面量**的原始文本（f-string 去掉插值部分）。"""
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        seg = _raw_segment(src, node)
        return [seg] if seg is not None else []
    if isinstance(node, ast.JoinedStr):
        seg = _raw_segment(src, node)
        if seg is None:
            return []
        out = []
        depth = 0
        cur = []
        for ch in seg:
            if ch == "{":
                depth += 1
                if depth == 1:
                    continue
            elif ch == "}":
                depth -= 1
                if depth == 0:
                    out.append("".join(cur))
                    cur = []
                    continue
            if depth == 0:
                cur.append(ch)
        out.append("".join(cur))
        return out
    return []


def gbk_bad_chars(text: str) -> List[str]:
    """该文本里 GBK 不可编码的字符（返回码位与字符名，不返回原字符）。"""
    bad = []
    for ch in text:
        try:
            ch.encode(BAD_ENCODING)
        except UnicodeEncodeError:
            try:
                name = unicodedata.name(ch)
            except ValueError:
                name = "?"
            bad.append("U+%04X %s" % (ord(ch), name))
    return bad


def read_text(path: str) -> str:
    """严格读（UTF-8，坏字节替换）。门禁不因编码问题崩掉。

    抗 TOCTOU 的读点走 tools/xmfs.py 的 XmSourceCache.get（只吞
    FileNotFoundError）；本函数保留为**低层读**，自测靠替换它来模拟"列举后、
    读取前被并行删除"。
    """
    return xmfs.read_text(path)


def new_cache() -> xmfs.XmSourceCache:
    """本门禁的读点缓存（读点经 tools/xmfs.py 的统一安全入口）。"""
    return xmfs.XmSourceCache(tool="gbkscan", reader=lambda path: read_text(path))


def scan_file(path: str, rel: str, cache: xmfs.XmSourceCache) -> List[Hit]:
    """扫一个 .py 文件的 print 字面量。

    文件已消失时返回空清单并记进消失台账：**不得崩**（崩掉的话上层分不清是
    "判据失败"还是"工具崩了"）。
    """
    src = cache.get(rel, path)
    if src is None:
        return []                              # 文件已消失：跳过，不崩
    try:
        tree = ast.parse(src, filename=path)
    except SyntaxError as exc:
        return [Hit(rel, exc.lineno or 0, "SYNTAXERROR", "文件无法解析：%s" % exc.msg)]
    lines = src.split("\n")
    hits: List[Hit] = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call) or not _is_print_like(node):
            continue
        args = list(node.args) + [kw.value for kw in node.keywords]
        for arg in args:
            for raw in _literal_texts(src, arg):
                bad = gbk_bad_chars(raw)
                if not bad:
                    continue
                lineno = getattr(arg, "lineno", node.lineno)
                ctx = lines[lineno - 1] if 0 < lineno <= len(lines) else ""
                for ch in ctx:
                    try:
                        ch.encode(BAD_ENCODING)
                    except UnicodeEncodeError:
                        ctx = ctx.replace(ch, "<U+%04X>" % ord(ch))
                hits.append(Hit(rel, lineno, " ".join(bad), ctx.strip()[:120]))
    return hits


def scan(tools_dir: str, root: str, cache: Optional[xmfs.XmSourceCache] = None) -> List[Hit]:
    """扫 tools_dir 下全部 .py。

    **集合类判据按新集合判断**：已消失的文件不进扫描集合（文件集合本身就是
    "扫了多少个 .py"这个读数的分母，留着它会虚报覆盖面）。
    """
    if cache is None:
        cache = new_cache()
    hits: List[Hit] = []
    for dirpath, dirs, files in os.walk(tools_dir):
        dirs.sort()
        for name in sorted(files):
            if not name.endswith(".py"):
                continue
            full = os.path.join(dirpath, name)
            rel = os.path.relpath(full, root).replace("\\", "/")
            hits += scan_file(full, rel, cache)
    return hits


def selftest() -> int:
    r"""判据自测：正例必须命中、反例必须不命中。跑的是**真实的 scan()**。

    正例覆盖四种会进 stdout 的形态（print / sys.stdout.write / 日志方法），
    反例覆盖四种不得命中的形态（注释 / docstring / 非 print 代码 /
    已用 \u 转义的字面量）——最后一条是本门禁**给出的规避手段本身**，
    它必须不命中，否则规避手段形同虚设。
    """
    arrow = "\u21d2"          # 右双箭头：GBK 不可编码
    warn = "\u26a0"           # 警告标：GBK 不可编码
    tick = "\u2717"           # 叉：GBK 不可编码
    hit_cases = [
        ("GB1", "print 字面量含 U+21D2", "print('a %s b')\n" % arrow),
        ("GB2", "print 字面量含 U+26A0", "print('%s attention')\n" % warn),
        ("GB3", "sys.stdout.write 形态", "import sys\nsys.stdout.write('x %s')\n" % arrow),
        ("GB4", "日志方法形态", "logger.info('%s x')\n" % tick),
    ]
    miss_cases = [
        ("GB5", "注释行含 U+21D2：注释永不打印", "# print('a %s b')\n" % arrow),
        ("GB6", "docstring 含 U+21D2：永不打印", '"""note %s"""\n' % arrow),
        ("GB7", "非 print 代码行含 U+21D2", "s = '%s'\n" % arrow),
        ("GB8", "已用 \\u 转义的字面量：规避手段本身", "print('a \\u21d2 b')\n"),
        ("GB9", "GBK 可编码字符不得误判", "print('a \u2192 b \u2605')\n"),
        ("GB10", "非 .py 文件不扫", "print('a %s b')\n" % arrow),
    ]
    failures = 0
    total = 0
    with tempfile.TemporaryDirectory(prefix="xmath_gbkscan_selftest_") as tmp:
        names = {}
        for cid, _desc, content in hit_cases:
            fn = "case_%s.py" % cid
            names[cid] = fn
            with open(os.path.join(tmp, fn), "w", encoding="utf-8", newline="\n") as f:
                f.write(content)
        for cid, _desc, content in miss_cases:
            fn = "case_%s.txt" % cid if cid == "GB10" else "case_%s.py" % cid
            names[cid] = fn
            with open(os.path.join(tmp, fn), "w", encoding="utf-8", newline="\n") as f:
                f.write(content)
        got = set(h.rel for h in scan(tmp, tmp))
        for cid, desc, _c in hit_cases:
            total += 1
            if names[cid] not in got:
                failures += 1
                print("selftest FAILED %s 漏检（应命中未命中）：%s" % (cid, desc))
        for cid, desc, _c in miss_cases:
            total += 1
            if names[cid] in got:
                failures += 1
                print("selftest FAILED %s 假红（不该命中却命中）：%s" % (cid, desc))
    # ── TOCTOU 端到端：文件在"列举后、读取前"被并行删掉 => 不得崩溃 ──
    # 为什么要专门造这个场景：门禁与并行组员同时跑在同一棵树上，组员删文件会让
    # "列目录 -> 读文件"之间的窗口里文件消失 => 未捕获的 FileNotFoundError =>
    # **门禁崩掉**（退出码非 0、无任何报告）。上层看到的是"门禁红了"，却分不清
    # 是"判据失败"还是"工具崩了"——那是最坏的一类不可诊断失败。
    with tempfile.TemporaryDirectory(prefix="xmath_gbkscan_vanish_") as tmp:
        with open(os.path.join(tmp, "case_vanish.py"), "w",
                  encoding="utf-8", newline="\n") as f:
            f.write("print('plain ascii')\n")
        orig_read = read_text

        def vanishing_read(path: str) -> str:
            try:
                os.remove(path)      # 模拟并行组员在列举与读取之间删掉了文件
            except OSError:
                pass
            return orig_read(path)

        globals()["read_text"] = vanishing_read
        try:
            cache = new_cache()
            total += 1
            crashed = False
            try:
                scan(tmp, tmp, cache)
            except Exception as exc:          # 崩了就是失败（不是"没发现问题"）
                crashed = True
                failures += 1
                print("selftest FAILED TOCTOU-P1：文件在列举后消失时门禁不得崩溃，"
                      "实得异常 %r" % (exc,))
            total += 1
            if not crashed and cache.vanished_count() < 1:
                failures += 1
                print("selftest FAILED TOCTOU-P2：消失的文件必须被跳过并记账，"
                      "实得 vanished=%d 条" % cache.vanished_count())
            total += 1
            if not crashed and "跳过" not in cache.hint():
                failures += 1
                print("selftest FAILED TOCTOU-P3：汇总提示必须说明跳过了几个文件，"
                      "实得 %r" % cache.hint())
        finally:
            globals()["read_text"] = orig_read

    if failures:
        print("selftest FAILED: %d/%d 例失败" % (failures, total))
        return 1
    print("selftest OK: %d 例全部符合预期（正例必须命中 / 反例必须不命中）" % total)
    return 0


def _fix_stdio() -> None:
    """把 stdout/stderr 钉成 UTF-8（管道场景），控制台保留本机编码。

    这本身就是本门禁给出的**第二个规避手段**：即便源码里出现了非 GBK 字符，
    管道下也不会崩。第一个手段是源码里用 \\u 转义（源文件仍是 ASCII）。
    """
    for stream in (sys.stdout, sys.stderr):
        try:
            if stream.isatty():
                stream.reconfigure(errors="replace")
            else:
                stream.reconfigure(encoding="utf-8", errors="replace")
        except (AttributeError, ValueError, OSError):
            pass


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="XMath 门禁工具编码可打印性门禁（GBK 不可编码字符）")
    ap.add_argument("--root", default=".", help="仓库根目录（默认当前目录）")
    ap.add_argument("--selftest", action="store_true",
                    help="只跑判据自测（正反例），不扫描 tools/")
    args = ap.parse_args(list(argv) if argv is not None else None)

    if args.selftest:
        return selftest()

    root = os.path.abspath(args.root)
    if not os.path.isdir(root):
        print("ERROR: 仓库根不存在: %s" % root)
        return 3
    tools = os.path.join(root, "tools")
    if not os.path.isdir(tools):
        print("gbkscan SKIPPED: 未找到 %s，无扫描面" % tools)
        print("            未跑不等于通过：本门禁当前什么都没检查")
        return 2

    cache = new_cache()
    hits = scan(tools, root, cache)
    # 已消失文件的汇总提示（**在命中之前打**：读者先知道"哪些文件没查"，
    # 再看命中，才不会把"没查"误读成"通过"）。
    hint = cache.hint()
    if hint:
        print(hint)
    for h in hits:
        print("ERROR %s:%d print 字面量含 gbk 不可编码字符（%s）——"
              "ctest 管道下会崩掉整个门禁" % (h.rel, h.line, h.chars))
        print("      %s" % h.context)
        print("      规避：用 \\u 转义写该字符（如 \\u21d2），"
              "或在脚本开头把 stdout 钉成 UTF-8（sys.stdout.reconfigure(encoding='utf-8')）")
    print("gbkscan: 扫描 %s，命中 %d" % (os.path.relpath(tools, root).replace("\\", "/"),
                                       len(hits)))
    if hits:
        print("gbkscan FAILED: %d 处 print 字面量在管道下会崩" % len(hits))
        return 1
    print("gbkscan OK: 命中 0")
    return 0


if __name__ == "__main__":
    _fix_stdio()
    sys.exit(main())
