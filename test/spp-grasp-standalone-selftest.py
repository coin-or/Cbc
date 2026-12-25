#!/usr/bin/env python3
"""Exercise the standalone strengthening and SppGrasp CLI actions."""
import argparse
import csv
import gzip
import importlib.util
import math
import os
from pathlib import Path
import random
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cbc", type=Path, default=HERE.parent / "src/cbc")
    parser.add_argument("--serial-build", action="store_true")
    parser.add_argument("--capi-test", type=Path)
    parser.add_argument("--cpp-test", type=Path)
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

        rng = random.Random(108)
        nrows = 45
        columns = [(100, [(j, 1)]) for j in range(nrows)]
        columns += [(rng.randrange(40, 200),
                     [(i, 1) for i in rng.sample(range(nrows), rng.randrange(2, 7))])
                    for _ in range(250)]
        seed_problem = work / "seed.mps"
        fixtures.write_mps(seed_problem, ["E"] * nrows, columns)

        def seed_run(seed, threads, explicit=True, progress=False):
            output = work / "seed.sol"
            options = ["-sppGraspThreads", str(threads), "-sppGraspIterations", "4",
                       "-sppGraspWork", "1", "-sppGraspTime", "30"]
            if not args.serial_build:
                options += ["-threads", str(threads)]
            if explicit:
                options += ["-randomCbcSeed", str(seed)]
            if progress:
                options += ["-progressCsv", str(work / "seed.csv")]
            result = subprocess.run(
                [str(args.cbc), str(seed_problem), "-log", "0", *options,
                 "-doSppGrasp", "-solu", str(output), "-quit"],
                capture_output=True, text=True, timeout=60, check=True)
            assert "No match for" not in result.stdout + result.stderr, result.stdout
            lines = output.read_text().splitlines()
            return float(lines[0].split()[-1]), tuple(lines[1:])

        for threads in ((1,) if args.serial_build else (1, 3)):
            one = seed_run(1, threads)
            assert one == seed_run(1, threads), (threads, one)
            assert one == seed_run(1, threads, progress=True), threads
            assert one != seed_run(2, threads), threads
            assert seed_run(42, threads) == seed_run(42, threads, explicit=False)
            assert seed_run(-1, threads) == seed_run(42, threads)
            assert seed_run(2147483647, threads) == seed_run(2147483647, threads)
            seed_run(0, threads)
            if threads > 1:
                assert seed_run(2, threads)[0] < seed_run(2, 1)[0]
                assert seed_run(1639289091, threads) == seed_run(1639289091, threads)
            for seed in (1, 2, 2147483647):
                expected = seed_run(seed, threads)[0]
                for executable, modes in ((args.cpp_test, ["cpp"]),
                                          (args.capi_test, ["typed", "named", "override", "clone"])):
                    if executable:
                        for mode in modes:
                            result = subprocess.run(
                                [str(executable), "--seed-test", str(seed_problem),
                                 str(seed), str(threads), mode,
                                 "serial" if args.serial_build else "threaded"],
                                capture_output=True, text=True, timeout=60, check=True)
                            marker = [line for line in result.stdout.splitlines()
                                      if line.startswith("seed-objective ")]
                            assert len(marker) == 1 and float(marker[0].split()[1]) == expected, result.stdout
            for executable, mode in ((args.cpp_test, "cpp"), (args.capi_test, "typed")):
                if executable:
                    result = subprocess.run(
                        [str(executable), "--seed-test", str(seed_problem),
                         "0", str(threads), mode,
                         "serial" if args.serial_build else "threaded"],
                        capture_output=True, text=True, timeout=60, check=True)
                    assert "seed-objective " in result.stdout, result.stdout
            if args.capi_test:
                seed_options = work / "seed-options.txt"
                seed_options.write_text(
                    "-solve -solu ignored.sol -randomCbcSeed 2\n"
                    "-solu=ignored-again.sol -basisOut ignored.bas -log 0\n"
                )
                env = os.environ.copy()
                env["COIN_CBC_OPTIONS"] = str(seed_options)
                result = subprocess.run(
                    [str(args.capi_test), "--seed-test", str(seed_problem),
                     "1", str(threads), "named",
                     "serial" if args.serial_build else "threaded"],
                    env=env, cwd=work, capture_output=True, text=True, timeout=60, check=True)
                marker = [line for line in result.stdout.splitlines()
                          if line.startswith("seed-objective ")]
                assert len(marker) == 1 and float(marker[0].split()[1]) == seed_run(2, threads)[0], result.stdout
                assert not (work / "ignored.sol").exists()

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
                        "-doStrengthening", "-doSppGrasp", "-solu", str(solution)])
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
                    "-doStrengthening", "-doSppGrasp"])
        assert "SppGrasp coverage tuning applied: stage standalone;" in text, text
        assert "iterations 0" in text, text

        after = work / "after-solve.sol"
        run([*common, "-doStrengthening", "-doSppGrasp",
             "-sec", "0", "-solve", "-solu", str(after)])
        read_solution(after)

        for solve in (False, True):
            output = work / f"original-rows-{solve}.sol"
            exported = work / f"strengthened-{solve}.mps"
            actions = ["-doStrengthening", "-doSppGrasp"]
            if solve:
                actions += ["-sec", "0", "-solve"]
            run([*common, *actions, "-printingOptions", "all", "-solu", str(output),
                 "-presolve", "off", "-export", str(exported)])
            rows = {line.split()[1] for line in output.read_text().splitlines()[1:]
                    if len(line.split()) >= 2}
            assert {"R0", "R1", "R2"} <= rows, rows
            for line in output.read_text().splitlines()[1:]:
                fields = line.split()
                if len(fields) >= 4:
                    assert fields[-1].lower() == "nan", line
            if exported.exists():
                exported_text = exported.read_text()
            else:
                with gzip.open(str(exported) + ".gz", "rt") as stream:
                    exported_text = stream.read()
            exported_rows = exported_text.split("ROWS", 1)[1].split("COLUMNS", 1)[0]
            assert sum(1 for line in exported_rows.splitlines() if line.strip().startswith("E ")) == 2, exported_rows

        unchanged = work / "unchanged-rows.sol"
        run([*common, "-rowReductions", "off", "-doStrengthening", "-solve",
             "-printingOptions", "all", "-solu", str(unchanged)])
        duals = [float(line.split()[-1]) for line in unchanged.read_text().splitlines()[1:]
                 if len(line.split()) >= 4]
        assert duals and all(math.isfinite(value) for value in duals), duals

        report = work / "original-rows-check.tsv"
        run([*common, "-doStrengthening", "-initialSolve",
             "-checkSolution", str(report)])
        assert "lp_optimal\tunknown" in report.read_text(), report.read_text()
        assert "largest_dual_error\tunavailable" in report.read_text(), report.read_text()

        for alias in ("-strengthenModel", "-runSppGrasp"):
            result = subprocess.run(
                [str(args.cbc), str(problem), alias, "-quit"],
                capture_output=True, text=True, timeout=30)
            assert ("No match for" in result.stdout + result.stderr
                    or "Unrecognized parameter" in result.stdout + result.stderr), result.stdout

        text = run(["-sppGraspIterations", "0", "-doSppGrasp",
                    "-sppGraspNativePreLp", "on", "-sppGrasp", "on",
                    "-sppGraspTuningProfile", str(profile),
                    "-preprocess", "off", "-maxNodes", "0", "-solve"])
        assert "skipped: standalone SppGrasp already ran" in text, text
        assert "stage original" not in text, text
        failed = subprocess.run(
            [str(args.cbc), str(seed_problem), "-log", "2",
             "-sppGraspTime", "0", "-doSppGrasp", "-sppGraspTime", "30",
             "-sppGraspWork", ".01", "-sppGraspNativePreLp", "off",
             "-sppGraspTuningProfile", str(profile), "-sppGrasp", "on",
             "-preprocess", "off", "-maxNodes", "0", "-solve", "-quit"],
            capture_output=True, text=True, timeout=60, check=True)
        text = failed.stdout + failed.stderr
        assert "SppGrasp skipped: time limit reached" in text, text
        assert "skipped: standalone SppGrasp already ran" not in text, text
        assert "SppGrasp coverage tuning applied: stage original;" in text, text
        root = subprocess.run(
            [str(args.cbc), str(HERE / "spp-grasp-progress-max-offset.mps"), "-log", "2",
             "-sppGraspIterations", "0", "-doSppGrasp", "-sppGraspNativePreLp", "on",
             "-sppGrasp", "on", "-preprocess", "off", "-maxNodes", "0", "-solve", "-quit"],
            capture_output=True, text=True, timeout=30, check=True)
        assert "stage root" in root.stdout, root.stdout

        for threads in ((1,) if args.serial_build else (1, 3)):
            trace = work / f"progress-{threads}.csv"
            log = work / f"progress-{threads}.log"
            solution = work / f"progress-{threads}.sol"
            thread_options = (["-sppGraspThreads", str(threads)] if args.serial_build else
                              ["-threads", str(threads), "-sppGraspThreads", str(threads)])
            text = run([*common, *thread_options,
                        "-progressCsv", str(trace), "-doStrengthening",
                        "-doSppGrasp", "-solu", str(solution)])
            with trace.open() as stream:
                rows = list(csv.DictReader(stream))
            assert rows[1]["source"] == "SppGraspStart", rows
            assert rows[-1]["source"] == "final", rows
            assert all(float(row["dual"]) <= -1e49 for row in rows), rows
            incumbents = [float(row["primal"]) for row in rows
                          if row["source"] == "SppGrasp"]
            assert incumbents and incumbents == sorted(incumbents, reverse=True), rows
            assert float(rows[-1]["primal"]) == incumbents[-1], rows
            read_solution(solution)
            log.write_text(f"# cmd: cbc -threads {threads}\n" + text)
            spec = importlib.util.spec_from_file_location("cbc_pdi", HERE / "cbc_pdi.py")
            pdi = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(pdi)
            events = pdi.run_events(log, trace, "auto")
            parsed = pdi.build_trace(events, False)
            assert events["event_source"] == "progressCsv", events
            assert parsed.status == "stopped" and parsed.final_primal == incumbents[-1], parsed

        max_trace = work / "max-progress.csv"
        subprocess.run(
            [str(args.cbc), str(HERE / "spp-grasp-progress-max-offset.mps"), "-maximize",
             "-log", "0", "-sppGraspIterations", "0", "-progressCsv", str(max_trace),
             "-doSppGrasp", "-sppGrasp", "off", "-preprocess", "off",
             "-sec", "5", "-solve", "-quit"],
            capture_output=True, text=True, timeout=30, check=True)
        with max_trace.open() as stream:
            rows = list(csv.DictReader(stream))
        assert all(row["source"] != "SppGraspStart" for row in rows), rows
        assert float(rows[1]["primal"]) == 8 and float(rows[-1]["primal"]) == 8, rows
        values = [float(row["primal"]) for row in rows if abs(float(row["primal"])) < 1e49]
        assert values == sorted(values), rows

        mixed = work / "mixed-max.mps"
        combos = [
            (23, [2, 3, 4, 5, 7]), (38, [1, 2, 4, 6, 7]), (32, [0, 1, 4, 5]),
            (72, [2, 6]), (49, [0, 1, 3, 6, 7]), (40, [1, 5]),
            (22, [0, 4, 5]), (64, [0, 3, 5, 7]), (73, [1, 2, 3, 6]),
            (53, [0, 2]), (33, [1, 5, 6, 7]), (24, [0, 1, 2, 3, 7]),
            (65, [0, 2, 3]), (60, [1, 3, 6]),
        ]
        fixtures.write_mps(mixed, ["E"] * 8,
                           [(10, [(i, 1)]) for i in range(8)] +
                           [(cost, [(i, 1) for i in indices]) for cost, indices in combos])
        start = work / "mixed-max.before.mst"
        start.write_text("X11 1\nX15 1\nX1 1\nX4 1\n")
        trace = work / "mixed-max.csv"
        mixed_solution = work / "mixed-max.sol"
        subprocess.run(
            [str(args.cbc), str(mixed), "-maximize", "-log", "0",
             "-sppGraspIterations", "0", "-sppGraspWork", ".01",
             "-progressCsv", str(trace), "-doSppGrasp", "-mipstart", str(start),
             "-sppGrasp", "off", "-heuristics", "off", "-cuts", "off",
             "-preprocess", "off", "-presolve", "off", "-maxNodes", "0",
             "-sec", "5", "-solve", "-solu", str(mixed_solution), "-quit"],
            capture_output=True, text=True, timeout=30, check=True)
        with trace.open() as stream:
            rows = list(csv.DictReader(stream))
        assert any(row["source"] == "SppGrasp" and float(row["primal"]) == 152 for row in rows), rows
        assert any(row["source"] == "mipstart" and float(row["primal"]) == 156 for row in rows), rows
        assert float(rows[-1]["primal"]) == 156, rows
        x = {}
        for line in mixed_solution.read_text().splitlines()[1:]:
            fields = line.split()
            x[int(fields[1][1:])] = float(fields[2])
        objective = sum(10 * x.get(i, 0) for i in range(8))
        objective += sum(cost * x.get(i + 8, 0) for i, (cost, _) in enumerate(combos))
        assert objective == 156, x
        for row in range(8):
            activity = x.get(row, 0) + sum(x.get(i + 8, 0)
                                           for i, (_, indices) in enumerate(combos)
                                           if row in indices)
            assert activity == 1, (row, x)

        changed_trace = work / "changed-progress.csv"
        result = subprocess.run(
            [str(args.cbc), str(HERE / "spp-grasp-progress-max-offset.mps"), "-maximize",
             "-log", "0", "-sppGraspIterations", "0", "-progressCsv", str(changed_trace),
             "-doSppGrasp", "-minimize", "-sec", "0", "-solve", "-quit"],
            capture_output=True, text=True, timeout=30, check=True)
        with changed_trace.open() as stream:
            rows = list(csv.DictReader(stream))
        assert "Standalone progress history discarded" not in result.stdout + result.stderr
        assert all(row["source"] != "SppGrasp" for row in rows), rows
        result = subprocess.run(
            [str(args.cbc), str(HERE / "spp-grasp-progress-max-offset.mps"), "-maximize",
             "-log", "1", "-sppGraspIterations", "0", "-progressCsv", str(changed_trace),
             "-doSppGrasp", "-minimize", "-sec", "0", "-solve", "-quit"],
            capture_output=True, text=True, timeout=30, check=True)
        assert "Standalone progress history discarded" in result.stdout + result.stderr

        repeated_trace = work / "repeated-progress.csv"
        subprocess.run(
            [str(args.cbc), str(HERE / "spp-grasp-progress-max-offset.mps"), "-maximize",
             "-log", "0", "-sppGraspIterations", "0", "-progressCsv", str(repeated_trace),
             "-doSppGrasp", "-sec", "0", "-solve", "-solve", "-quit"],
            capture_output=True, text=True, timeout=30, check=True)
        with repeated_trace.open() as stream:
            rows = list(csv.DictReader(stream))
        assert all(row["source"] != "SppGrasp" for row in rows), rows

        missing = work / "no-solution.sol"
        text = run([*common, "-sec", "0", "-doSppGrasp", "-solu", str(missing)])
        assert "time limit reached" in text and not missing.exists(), text

        text = run([*common, "-cutoff", "-100", "-doSppGrasp", "-solu", str(missing)])
        assert "did not produce an integer solution" in text and not missing.exists(), text

        text = run(["-boundPropLevel", "fixpoint", "-singletonBounds", "off",
                    "-clqstrengthen", "off", "-coefStrengthening", "off",
                    "-rowReductions", "off", "-sec", "0", "-doStrengthening"])
        assert "TIME LIMIT" in text, text

        fixtures.write_mps(problem, ["E", "E", "E"], [
            (1, [(0, 1), (1, 1)]),
            (1, [(1, 1), (2, 1)]),
            (1, [(0, 1), (2, 1)]),
        ])
        artificial_trace = work / "artificial-progress.csv"
        text = run(["-sppGraspArtificial", "1.1", "-sppGraspIterations", "20",
                    "-progressCsv", str(artificial_trace), "-doSppGrasp"])
        assert "SppGrasp run result" in text, text
        with artificial_trace.open() as stream:
            rows = list(csv.DictReader(stream))
        assert all(float(row["primal"]) >= 1e49 for row in rows), rows
        assert rows[-1]["source"] == "final", rows

        fixtures.write_mps(problem, ["E"], [(1, [(0, 1)]), (1, [(0, 1)])],
                           rhs_values=[2])
        text = run([*common, "-doSppGrasp", "-solu", str(missing)])
        assert "not applicable" in text and not missing.exists(), text
    print("spp-grasp standalone CLI: all checks passed")


if __name__ == "__main__":
    main()
