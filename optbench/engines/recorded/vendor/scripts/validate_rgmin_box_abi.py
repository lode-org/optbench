"""Check the bounded quadratic through an already-built optimizer C ABI."""

import argparse
import ctypes as ct
import hashlib
import json
from pathlib import Path


class Tensor(ct.Structure):
    _fields_ = [
        ("data", ct.c_void_p),
        ("device", ct.c_int32 * 2),
        ("ndim", ct.c_int32),
        ("dtype", ct.c_uint8 * 4),
        ("shape", ct.POINTER(ct.c_int64)),
        ("strides", ct.POINTER(ct.c_int64)),
        ("offset", ct.c_uint64),
    ]


class Managed(ct.Structure):
    _fields_ = [
        ("version", ct.c_uint32 * 2),
        ("context", ct.c_void_p),
        ("deleter", ct.c_void_p),
        ("flags", ct.c_uint64),
        ("tensor", Tensor),
    ]


class Control(ct.Structure):
    _fields_ = [
        ("maxiter", ct.c_size_t),
        ("gtol", ct.c_double),
        ("istep", ct.c_double),
        ("memory", ct.c_size_t),
        ("maxmove", ct.c_double),
    ]


class Report(ct.Structure):
    _fields_ = [
        ("value", ct.c_double),
        ("steps", ct.c_size_t),
        ("grad_norm", ct.c_double),
    ]


def data(pointer):
    managed = pointer.contents
    tensor = managed.tensor
    assert managed.version[0] == 1
    assert tensor.device[0] == 1 and tensor.ndim == 1 and tensor.shape[0] == 2
    assert list(tensor.dtype) == [2, 64, 1, 0]
    assert not tensor.strides or tensor.strides[0] == 1
    return (ct.c_double * 2).from_address(tensor.data + tensor.offset)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", required=True, type=Path)
    args = parser.parse_args()
    lib = ct.CDLL(str(args.library.resolve()))
    tensor = ct.POINTER(Managed)
    dp = ct.POINTER(ct.c_double)
    callback_type = ct.CFUNCTYPE(ct.c_int, ct.c_void_p, tensor, dp, tensor)
    signatures = {
        "rgmin_tensor_borrow_cpu_f64": ([dp, ct.c_size_t], tensor),
        "rgmin_tensor_free": ([tensor], None),
        "rgmin_solver_create": (
            [ct.c_int, ct.POINTER(Control), ct.c_size_t],
            ct.c_void_p,
        ),
        "rgmin_solver_free": ([ct.c_void_p], None),
        "rgmin_solver_set_highs": ([ct.c_void_p, ct.c_int], ct.c_int),
        "rgmin_solver_set_box": ([ct.c_void_p, dp, dp, ct.c_size_t], ct.c_int),
        "rgmin_solver_step_fg": (
            [ct.c_void_p, callback_type, ct.c_void_p, tensor, ct.POINTER(Report)],
            ct.c_int,
        ),
    }
    for name, (arguments, result) in signatures.items():
        function = getattr(lib, name)
        function.argtypes, function.restype = arguments, result
    errors, evaluations = [], []

    @callback_type
    def objective(user, point, value, gradient):
        try:
            x, g = data(point), data(gradient)
            assert x[1] >= 0.0
            evaluations.append(list(x))
            g[0], g[1] = x[0], x[1] + 1.0
            value[0] = 0.5 * (g[0] ** 2 + g[1] ** 2)
            return 0
        except Exception as error:
            errors.append(repr(error))
            return 2

    records = []
    for distance in (1e-8, 1e-12):
        control = Control(0, 1e-10, 1.0, 8, 0.0)
        x = (ct.c_double * 2)(3.0, distance)
        lower = (ct.c_double * 2)(float("-inf"), 0.0)
        solver = lib.rgmin_solver_create(3, ct.byref(control), 2)
        xt = lib.rgmin_tensor_borrow_cpu_f64(x, 2)
        assert solver and xt
        try:
            assert lib.rgmin_solver_set_highs(solver, 1) == 0
            assert lib.rgmin_solver_set_box(solver, lower, None, 2) == 0
            report = Report()
            before = len(evaluations)
            status = lib.rgmin_solver_step_fg(
                solver, objective, None, xt, ct.byref(report)
            )
            passed = (
                status == 0
                and not errors
                and abs(x[0]) < 1e-10
                and abs(x[1]) < 1e-10
                and abs(report.value - 0.5) < 1e-12
                and report.grad_norm <= 1e-10
            )
            records.append(
                {
                    "initial_distance": distance,
                    "coordinates": list(x),
                    "value": report.value,
                    "gradient_norm": report.grad_norm,
                    "steps": report.steps,
                    "objective_evaluations": len(evaluations) - before,
                    "status": status,
                    "passed": passed,
                }
            )
        finally:
            lib.rgmin_tensor_free(xt)
            lib.rgmin_solver_free(solver)
    print(
        json.dumps(
            {
                "library": str(args.library),
                "library_sha256": hashlib.sha256(args.library.read_bytes()).hexdigest(),
                "validator_sha256": hashlib.sha256(
                    Path(__file__).read_bytes()
                ).hexdigest(),
                "oracle_calls": 0,
                "errors": errors,
                "cases": records,
            },
            indent=2,
        )
    )
    return 0 if all(row["passed"] for row in records) else 1


if __name__ == "__main__":
    raise SystemExit(main())
