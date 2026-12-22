#!/usr/bin/env python3
"""Exercise the standalone strengthening and SppGrasp CLI actions."""
import argparse
import importlib.util
from pathlib import Path
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cbc", type=Path, default=HERE.parent / "src/cbc")
    parser.add_argument("--serial-build", action="store_true")
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location(
        "fixtures", HERE / "spp-grasp-adaptive-features-selftest.py")
    fixtures = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fixtures)

    with tempfile.TemporaryDirectory(prefix="cbc-spp-standalone-") as directory:
        work = Path(directory)
        problem = work / "spp.mps"
        fixtures.write_mps(problem, ["E", "E", "E"], [
            (2, [(0, 1), (2, 1)]),
            (3, [(1, 1)]),
            (1, [(0, 1), (1, 1), (2, 1)]),
        ])

        def run(options):
            result = subprocess.run(
                [str(args.cbc), str(problem), "-log", "2", *options, "-quit"],
                capture_output=True, text=True, timeout=30, check=True)
            text = result.stdout + result.stderr
            assert "No match for" not in text and "Illegal" not in text, text
            return text

        def read_solution(path):
            lines = path.read_text().splitlines()
            assert lines[0].startswith("Stopped"), lines[0]
            values = {}
            for line in lines[1:]:
                fields = line.split()
                values[fields[1]] = float(fields[2])
            x = [values.get(f"X{i}", 0.0) for i in range(3)]
            assert abs(x[0] + x[2] - 1) < 1e-8, x
            assert abs(x[1] + x[2] - 1) < 1e-8, x
            return x

        common = ["-boundPropLevel", "off", "-singletonBounds", "off",
                  "-clqstrengthen", "off", "-coefStrengthening", "off",
                  "-sppGraspIterations", "0", "-sppGraspWork", ".01"]
        for threads in ((1,) if args.serial_build else (1, 3)):
            solution = work / f"standalone-{threads}.sol"
            thread_options = (["-sppGraspThreads", "3"] if args.serial_build else
                              ["-threads", str(threads), "-sppGraspThreads", "0"])
            text = run([*common, *thread_options,
                        "-strengthenModel", "-runSppGrasp", "-solu", str(solution)])
            assert "Row reductions: 1 rows removed" in text, text
            assert "iterations 0" in text, text
            assert "Stopped after SppGrasp" in solution.read_text(), text
            assert "Optimal objective" not in text, text
            if threads > 1:
                assert "SppGrasp parallel: 3 restarts" in text, text
            read_solution(solution)

        profile = work / "profile.params"
        profile.write_text("lns 50\n")
        text = run([*common, "-sppGraspTuningProfile", str(profile),
                    "-strengthenModel", "-runSppGrasp"])
        assert "SppGrasp coverage tuning applied: stage standalone;" in text, text
        assert "iterations 0" in text, text

        after = work / "after-solve.sol"
        run([*common, "-strengthenModel", "-runSppGrasp",
             "-sec", "0", "-solve", "-solu", str(after)])
        read_solution(after)

        missing = work / "no-solution.sol"
        text = run([*common, "-sec", "0", "-runSppGrasp", "-solu", str(missing)])
        assert "time limit reached" in text and not missing.exists(), text

        text = run([*common, "-cutoff", "-100", "-runSppGrasp", "-solu", str(missing)])
        assert "did not produce an integer solution" in text and not missing.exists(), text

        text = run(["-boundPropLevel", "fixpoint", "-singletonBounds", "off",
                    "-clqstrengthen", "off", "-coefStrengthening", "off",
                    "-rowReductions", "off", "-sec", "0", "-strengthenModel"])
        assert "TIME LIMIT" in text, text

        fixtures.write_mps(problem, ["E"], [(1, [(0, 1)]), (1, [(0, 1)])],
                           rhs_values=[2])
        text = run([*common, "-runSppGrasp", "-solu", str(missing)])
        assert "not applicable" in text and not missing.exists(), text
    print("spp-grasp standalone CLI: all checks passed")


if __name__ == "__main__":
    main()
