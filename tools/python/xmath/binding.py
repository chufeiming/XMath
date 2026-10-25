#!/usr/bin/env python3
r"""
XMath — 工业级数学库内核引擎
文件:   tools/python/xmath/binding.py
模块:   l11-platform（Python ctypes 绑定层） / binding（C-09 语义接缝）
职责:   只读借用（零拷贝）/ 值语义（副本）/ 写入拒绝（恒拒）三条接缝的 Python 封装
版权:   Copyright (c) 2026 XMath Project, Apache-2.0
说明:
   **R1 本模块是 28 篇 Q-01 裁定的"C-09 语义接缝写死"的落地**：只读借用走指针
   （零拷贝）/ 值语义副本走数组拷贝 / **写入请求恒被拒**。三条**各有断言**
   （见 tools/python/selfcheck.py）。

   **R2 只读借用 = 传指针，零拷贝**：`XmPlatform_BindingLeaseView` 产出与源视图
   **共享同一缓冲**的只读视图 ⇒ Python 侧用"**产出视图的元素基址落在源缓冲区间
   内**"作为零拷贝的**可判定证据**（不是"相信文档"）。

   **R3 值语义 = 传数组副本**：`XmPlatform_BindingValueCopy` 把源视图物化成
   调用方自有的副本 ⇒ Python 侧用"**改动副本不影响源缓冲**"作为值语义的
   **可判定证据**（该操作按位精确 ⇒ 误差界恒为 `{0,0}`，03 篇 §8 范式 1 先例）。

   **R4 写入请求恒被拒**：公共头 `XmPlatform_BindingRequestWrite` 的契约是
   "**恒返回 `XM_UNSUPPORTED`**"（include/XMath/Platform/Binding.h 盒式头 R3：
   可写别名会让绑定层无法保证别名分析与并发写的正确性）⇒ 本模块**不提供**
   任何"把可写缓冲交给库"的入口；唯一相关的路径 `request_write()` **恒抛异常**
   并说明理由 ⇒ 调用方要走写路径，唯一合法做法是 `value_copy()` 先取副本。

   **R5 借用视图不带写权限**：租约（`XmBindingLease`）**不含任何写权限位**
   （公共头盒式头 R5）⇒ 本模块的 `BorrowedLease` 也**不提供**写入方法；
   它的 `data` 是 `bytes`（只读快照），真正的零拷贝内容通过**下标读取**访问。
依赖:   同仓 tools/python/xmath/_core.py（仅标准库）
导出:   ArrayView / BorrowedLease / WriteRequestRejected；
        make_view / lease_readonly / value_copy / request_write /
        element_count / byte_size / as_contiguous
不变量: 1) `lease_readonly` 产出的视图元素基址**落在源缓冲区间内**（零拷贝证据）；
        2) `value_copy` 的产物与源缓冲**互不影响**（值语义证据）；
        3) `request_write` **恒抛** `WriteRequestRejected`（写入恒被拒）。
线程:   只读（视图描述符本身不可变）
变更:
   2026-10-25  rev1  初版（28 篇 Q-01 裁定：零依赖 ctypes 绑定层）。
==============================================================================*/
"""

import ctypes

from . import _core
from ._core import DType, ErrBound, XmErrBoundC, XmArrayView, XmBindingLease


class WriteRequestRejected(_core.XmUnsupportedError):
    """写入请求被拒（**恒**发生）。

    @note 对应公共入口 `XmPlatform_BindingRequestWrite` 的契约"恒返回
       `XM_UNSUPPORTED`"（include/XMath/Platform/Binding.h 盒式头 R3）。
    @note 理由：可写别名会让绑定层无法保证别名分析与并发写的正确性（悬垂、竞态）
       （15 篇 §4.6）⇒ 合法路径是 `value_copy()` 先取副本再写。
    """


class ArrayView(object):
    """Python 侧的 `XmArrayView` 包装（**持有**底层缓冲 ⇒ 缓冲不会提前释放）。

    @note 公共面 `XmArrayView` 是**不拥有内存**的 POD（include/XMath/Platform/
       Array.h 盒式头 R2）⇒ 本包装额外持有一个 Python 侧的引用，把缓冲的寿命
       交给 Python 管理（避免悬垂视图）。
    """

    __slots__ = ("_view", "_buffer", "_dtype", "_elem_size")

    def __init__(self, c_view, buffer_ref, dtype, elem_size):
        self._view = c_view
        self._buffer = buffer_ref
        self._dtype = dtype
        self._elem_size = elem_size

    # ── 只读属性 ─────────────────────────────────────────────────────────────
    @property
    def c_view(self):
        """底层 `XmArrayView`（ctypes 结构体，供低层调用使用）。"""
        return self._view

    @property
    def dtype(self):
        """元素类型（`XmDType` 值）。"""
        return self._dtype

    @property
    def ndim(self):
        """维数（0 = 标量）。"""
        return self._view.ndim

    @property
    def dims(self):
        """各维长度（元组）。"""
        return tuple(self._view.dims[:self._view.ndim])

    @property
    def strides(self):
        """各维步长（**以元素计**，元组）。"""
        return tuple(self._view.strides[:self._view.ndim])

    @property
    def data_address(self):
        """元素基址（整数；`None` 表示空视图）。"""
        return self._view.data

    @property
    def buffer_span(self):
        """底层缓冲的 `(起址, 长度)` 区间（**零拷贝断言用**）。"""
        if self._buffer is None:
            return (0, 0)
        base = ctypes.addressof(self._buffer)
        return (base, ctypes.sizeof(self._buffer))

    def element_count(self):
        """元素总数（走公共入口 `XmPlatform_ArrayElementCount`）。"""
        out = ctypes.c_int64(0)
        status = _core.XmPlatform_ArrayElementCount(ctypes.byref(self._view),
                                                    ctypes.byref(out))
        _core.raise_for_status(status, context="XmPlatform_ArrayElementCount")
        return out.value

    def byte_size(self):
        """按行主序物化后的字节数（走公共入口 `XmPlatform_ArrayBytes`）。"""
        out = ctypes.c_int64(0)
        status = _core.XmPlatform_ArrayBytes(ctypes.byref(self._view),
                                             ctypes.byref(out))
        _core.raise_for_status(status, context="XmPlatform_ArrayBytes")
        return out.value

    def __repr__(self):
        return "ArrayView(dtype=%d, dims=%r, strides=%r)" % (
            self._dtype, self.dims, self.strides)


class BorrowedLease(object):
    """只读借用的租约 + 产出视图（**零拷贝**）。

    @note 本对象**不提供任何写入方法** ⇒ 持有租约不等于持有写权限
       （公共头盒式头 R5）。
    """

    __slots__ = ("_lease", "_view", "_source")

    def __init__(self, lease, view, source):
        self._lease = lease
        self._view = view
        self._source = source

    @property
    def lease(self):
        """底层 `XmBindingLease`（ctypes 结构体）。"""
        return self._lease

    @property
    def view(self):
        """产出的只读借用视图（`ArrayView`）。"""
        return self._view

    @property
    def source(self):
        """源视图（`ArrayView`）。"""
        return self._source

    @property
    def is_zero_copy(self):
        """零拷贝判定：**产出视图的元素基址落在源缓冲区间内**。"""
        span = self._source.buffer_span
        addr = self._view.data_address
        if addr is None or span[1] == 0:
            return False
        return span[0] <= addr < span[0] + span[1]

    def check_lease(self):
        """静态校验租约本身是否合规（走公共入口 `XmPlatform_BindingCheckLease`）。"""
        status = _core.XmPlatform_BindingCheckLease(ctypes.byref(self._lease))
        _core.raise_for_status(status, context="XmPlatform_BindingCheckLease")
        return True

    def __repr__(self):
        return "BorrowedLease(zero_copy=%s, data=%r)" % (
            self.is_zero_copy, self._view.data_address)


def make_view(values, dims=None, dtype=DType.F64):
    """构造一个**自有缓冲**的 C 连续行主序视图。

    @param[in] values 扁平的值序列（行主序）。
    @param[in] dims   形状（**默认** 1 维，长度 = `len(values)`）。
    @param[in] dtype  元素类型（**只支持 f64 与 f32** ⇒ 值序列按该档解释）。
    @return `ArrayView`（持有底层缓冲的引用 ⇒ 不会悬垂）。
    @note 公共面 `XmPlatform_MakeArrayView` **不分配内存**（视图不拥有 data）
       ⇒ 这里的缓冲由 Python 侧分配并持有。
    """
    if dtype == DType.F64:
        ctype = ctypes.c_double
    elif dtype == DType.F32:
        ctype = ctypes.c_float
    else:
        raise ValueError("本模块只支持 f64 / f32 视图（dtype=%r）" % (dtype,))
    if dims is None:
        dims = (len(values),)
    count = 1
    for d in dims:
        count *= int(d)
    if count != len(values):
        raise ValueError("形状 %r 的元素数 %d 与值序列长度 %d 不符" % (dims, count, len(values)))

    buffer_ref = (ctype * count)(*values) if count else (ctype * 1)()
    dim_array = (ctypes.c_int64 * len(dims))(*[int(d) for d in dims])
    out = XmArrayView()
    out.structSize = ctypes.sizeof(XmArrayView)
    status = _core.XmPlatform_MakeArrayView(
        int(dtype), dim_array, len(dims),
        ctypes.cast(buffer_ref, ctypes.c_void_p), ctypes.byref(out))
    _core.raise_for_status(status, context="XmPlatform_MakeArrayView")
    return ArrayView(out, buffer_ref, int(dtype), ctypes.sizeof(ctype))


def lease_readonly(view):
    """取一份**只读借用**视图（零拷贝）并给出租约。

    @param[in] view 源视图（`ArrayView`）。
    @return `BorrowedLease`。
    @note 公共面契约：产出视图与源视图**共享同一缓冲**；`owner` 取自源视图的
       `owner`（外部内存时为 `NULL` ⇒ 寿命归调用方）。
    @note 本函数**顺带自证零拷贝**：产出视图的元素基址必须落在源缓冲区间内，
       否则抛 `XmError`（说明库的行为与冻结契约不符）。
    """
    lease = XmBindingLease()
    lease.structSize = ctypes.sizeof(XmBindingLease)
    out = XmArrayView()
    out.structSize = ctypes.sizeof(XmArrayView)
    status = _core.XmPlatform_BindingLeaseView(
        ctypes.byref(view.c_view), ctypes.byref(lease), ctypes.byref(out))
    _core.raise_for_status(status, context="XmPlatform_BindingLeaseView")

    borrowed = ArrayView(out, view._buffer, view.dtype, view._elem_size)
    result = BorrowedLease(lease, borrowed, view)
    if not result.is_zero_copy:
        raise _core.XmError(
            _core.XM_BAD_PARAM,
            "只读借用产出的视图基址 %r 落在源缓冲区间 %r 之外 ⇒ 不是零拷贝"
            % (borrowed.data_address, view.buffer_span))
    return result


def value_copy(view):
    """取一份**值语义**副本（必然拷贝，改动不回流）。

    @param[in] view 源视图（`ArrayView`）。
    @return `(bytearray, ErrBound)`：副本字节 + 误差界（按位精确 ⇒ 恒为 `{0,0}`）。
    @note 副本由 Python 侧持有（`bytearray` ⇒ **可改**）⇒ 改动它**不会**回流到
       源缓冲，这正是值语义的**可判定证据**。
    """
    size = view.byte_size()
    buffer_ref = (ctypes.c_char * max(size, 1))()
    err = XmErrBoundC()
    status = _core.XmPlatform_BindingValueCopy(
        ctypes.byref(view.c_view), ctypes.cast(buffer_ref, ctypes.c_void_p),
        int(size), ctypes.byref(err))
    _core.raise_for_status(status, context="XmPlatform_BindingValueCopy")
    return bytearray(buffer_ref.raw[:size]), ErrBound.from_c(err)


def as_contiguous(view):
    """把视图物化成行主序连续缓冲（**必然拷贝**；公共面名带 `_Copy` 后缀）。

    @return `(bytearray, ErrBound)`。
    """
    size = view.byte_size()
    buffer_ref = (ctypes.c_char * max(size, 1))()
    err = XmErrBoundC()
    status = _core.XmPlatform_ArrayAsContiguousCopy(
        ctypes.byref(view.c_view), ctypes.cast(buffer_ref, ctypes.c_void_p),
        int(size), ctypes.byref(err))
    _core.raise_for_status(status, context="XmPlatform_ArrayAsContiguousCopy")
    return bytearray(buffer_ref.raw[:size]), ErrBound.from_c(err)


def request_write(lease=None):
    """请求以**可写**方式借用视图 —— **恒被拒**。

    @param[in] lease 租约（**可空**：空指针同样被拒）。
    @raise WriteRequestRejected **恒**抛（公共入口恒返回 `XM_UNSUPPORTED`）。
    @note 合法路径：先用 `value_copy()` 取副本，再在副本上写 ⇒ 不回流到库内存。
    """
    status = _core.XmPlatform_BindingRequestWrite(
        ctypes.byref(lease.lease) if lease is not None else None)
    if status == _core.XM_UNSUPPORTED:
        raise WriteRequestRejected(
            status,
            "写入请求被拒：本层不暴露可写引用语义（可写别名会让绑定层无法保证"
            "别名分析与并发写的正确性，15 篇 §4.6）⇒ 请改用 value_copy() 取副本后再写")
    _core.raise_for_status(status, context="XmPlatform_BindingRequestWrite")
    raise WriteRequestRejected(status, "写入请求未被拒绝（与冻结契约不符）")
