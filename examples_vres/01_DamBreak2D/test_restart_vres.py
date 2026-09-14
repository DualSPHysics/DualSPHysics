#!/usr/bin/env python3
"""Test del restart VRes, senza compilazione e senza dipendenze Python esterne."""

import argparse
import datetime
import json
import math
import os
from pathlib import Path
import shlex
import struct
import subprocess
import sys
import xml.etree.ElementTree as ET


CASE = "CaseDambreak2DVRes"
CASE_DIR = Path(__file__).resolve().parent
REPO = CASE_DIR.parents[1]
FORMATS = {2: "i", 3: "b", 4: "B", 5: "h", 6: "H", 7: "i", 8: "I",
           9: "q", 10: "Q", 11: "f", 12: "d", 20: "3i", 21: "3I",
           22: "3f", 23: "3d"}
FLOAT_TYPES = {11, 12, 22, 23}


class JbdReader:
    """Lettore del formato descritto in src/source/JBinaryData.{h,cpp}."""

    def __init__(self, path):
        self.data = Path(path).read_bytes()
        if len(self.data) < 64 or not self.data.startswith(b"#FileJBD "):
            raise ValueError(f"Header BI4 non valido: {path}")
        order = self.data[60]
        if order not in (0, 1, 10, 11):
            raise ValueError(f"Byte order BI4 non supportato: {order}")
        self.endian = "<" if order % 10 == 0 else ">"
        self.sizefmt = "Q" if order >= 10 else "I"
        self.pos = 64

    def take(self, size):
        end = self.pos + size
        if end > len(self.data):
            raise ValueError("File BI4 troncato")
        result = self.data[self.pos:end]
        self.pos = end
        return result

    def number(self, fmt="I"):
        fmt = self.endian + fmt
        values = struct.unpack(fmt, self.take(struct.calcsize(fmt)))
        return values[0] if len(values) == 1 else values

    def string(self):
        return self.take(self.number()).decode("utf-8")

    def marker(self, expected):
        if self.string() != expected:
            raise ValueError(f"Sezione BI4 non valida: attesa {expected!r}")

    def item(self):
        header_size = self.number()
        header_end = self.pos + header_size
        self.marker("\nITEM\n")
        name = self.string()
        self.number("i")  # Hide.
        self.number("i")  # HideValues.
        self.string()  # FmtFloat.
        self.string()  # FmtDouble.
        n_arrays, n_items, values_size = self.number(), self.number(), self.number()
        if self.pos != header_end:
            raise ValueError("Dimensione header ITEM non valida")
        values = {}
        if values_size:
            values_end = self.pos + values_size
            self.marker("\nVALUES")
            for _ in range(self.number()):
                key, dtype = self.string(), self.number("i")
                values[key] = self.string() if dtype == 1 else self.number(FORMATS[dtype])
            if self.pos != values_end:
                raise ValueError("Dimensione VALUES non valida")
        arrays = {}
        for _ in range(n_arrays):
            header_size = self.number()
            header_end = self.pos + header_size
            self.marker("\nARRAY")
            key = self.string()
            self.number("i")  # Hide.
            dtype = self.number("i")
            count, size = self.number(self.sizefmt), self.number(self.sizefmt)
            if self.pos != header_end:
                raise ValueError("Dimensione header ARRAY non valida")
            if dtype not in FORMATS:
                raise ValueError(f"Tipo ARRAY non supportato: {key}, {dtype}")
            fmt = self.endian + FORMATS[dtype]
            if size != count * struct.calcsize(fmt):
                raise ValueError(f"Dimensione array non valida: {key}")
            arrays[key] = (dtype, list(struct.iter_unpack(fmt, self.take(size))))
        children = [self.item() for _ in range(n_items)]
        return {"name": name, "values": values, "arrays": arrays, "children": children}

    def read(self):
        result = self.item()
        if self.pos != len(self.data):
            raise ValueError("Dati inattesi dopo la fine del file BI4")
        return result


def particle_item(node):
    if "Idp" in node["arrays"] or "Idpd" in node["arrays"]:
        return node
    for child in node["children"]:
        result = particle_item(child)
        if result is not None:
            return result
    return None


def compare_files(reference, restarted, args, particles):
    a, b = JbdReader(reference).read(), JbdReader(restarted).read()
    if particles:
        a, b = particle_item(a), particle_item(b)
        if a is None or b is None:
            raise ValueError("Array delle particelle mancanti")
    result = {"reference": str(reference), "restarted": str(restarted),
              "ok": True, "errors": [], "fields": {}}

    def error(message):
        result["ok"] = False
        result["errors"].append(message)

    for key in ("Cpart", "Npok", "NpTotal", "IdMax"):
        if a["values"].get(key) != b["values"].get(key):
            error(f"{key}: {a['values'].get(key)} != {b['values'].get(key)}")
    for key in ("TimeStep", "SymplecticDtPre"):
        av, bv = a["values"].get(key), b["values"].get(key)
        if av is None and bv is None:
            if key == "TimeStep":
                error("TimeStep mancante")
            continue
        if av is None or bv is None or not math.isclose(av, bv, rel_tol=0, abs_tol=1e-10):
            error(f"{key}: {av} != {bv}")
    result["time_reference"] = a["values"].get("TimeStep")
    result["time_restarted"] = b["values"].get("TimeStep")
    aa, ba = a["arrays"], b["arrays"]
    if set(aa) != set(ba):
        error(f"Array diversi: {sorted(set(aa) ^ set(ba))}")
    order_a = order_b = None
    if particles:
        key = "Idp" if "Idp" in aa else "Idpd"
        if key not in ba:
            error("Array ID mancante nel restart")
            return result
        ids_a, ids_b = aa[key][1], ba[key][1]
        if len(set(ids_a)) != len(ids_a) or len(set(ids_b)) != len(ids_b):
            error("ID duplicati")
            return result
        if set(ids_a) != set(ids_b):
            error(f"ID mancanti: {len(set(ids_a)-set(ids_b))}; aggiunti: {len(set(ids_b)-set(ids_a))}")
            return result
        order_a = sorted(range(len(ids_a)), key=ids_a.__getitem__)
        order_b = sorted(range(len(ids_b)), key=ids_b.__getitem__)
        result["particles"] = len(ids_a)
        if "Vel" not in aa or "Rhop" not in aa or not {"Pos", "Posd"} & set(aa):
            error("Array fisici delle particelle mancanti")
    elif not {"Mat", "Mass", "VelMot", "Pos", "Normals"} <= set(aa):
        error("Array dello stato VRes mancanti")
    for key in sorted(set(aa) & set(ba)):
        dtype, va = aa[key]
        dtype_b, vb = ba[key]
        if dtype != dtype_b or len(va) != len(vb):
            error(f"Tipo o dimensione differente per {key}")
            continue
        if particles and len(va) == len(order_a):
            va, vb = [va[i] for i in order_a], [vb[i] for i in order_b]
        count = bad = nonfinite = 0
        max_abs = sum_sq = 0.0
        for row_a, row_b in zip(va, vb):
            for av, bv in zip(row_a, row_b):
                count += 1
                if not math.isfinite(av) or not math.isfinite(bv):
                    bad += 1
                    nonfinite += 1
                    continue
                delta = abs(av-bv)
                max_abs = max(max_abs, delta)
                sum_sq += delta*delta
                tolerance = args.atol + args.rtol*abs(av) if dtype in FLOAT_TYPES else 0
                bad += delta > tolerance
        result["fields"][key] = {"max_abs": max_abs, "rms": math.sqrt(sum_sq/max(count, 1)),
                                  "outside_tolerance": bad, "nonfinite": nonfinite}
        if bad:
            error(f"{key}: {bad}/{count} componenti fuori tolleranza")
    return result


def run_command(command, logfile, outdir):
    command = [str(value) for value in command]
    with (outdir / "commands.txt").open("a") as stream:
        stream.write(shlex.join(command) + "\n")
    print(f"\n$ {shlex.join(command)}\nLog: {logfile}", flush=True)
    env = os.environ.copy()
    env["LD_LIBRARY_PATH"] = os.pathsep.join(filter(None, [str(REPO / "bin/linux"),
        str(REPO / "src/lib/linux_gcc"), env.get("LD_LIBRARY_PATH")]))
    with logfile.open("w") as log:
        process = subprocess.Popen(command, cwd=outdir, env=env, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, errors="replace")
        try:
            for line in process.stdout:
                log.write(line)
                log.flush()
                print(line, end="", flush=True)
            code = process.wait()
        except BaseException:
            process.terminate()
            try:
                process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait()
            raise
    if code:
        raise RuntimeError(f"Comando terminato con codice {code}; consultare {logfile}")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--cpu", action="store_true", help="Usa CPU invece della GPU")
    parser.add_argument("--gpu-id", type=int, default=0, help="Indice GPU")
    parser.add_argument("--threads", type=int, default=8, help="Thread per esecuzione CPU")
    parser.add_argument("--solver", type=Path, default=REPO / "bin/linux/DualSPHysics6.0_linux64")
    parser.add_argument("--gencase", type=Path, default=REPO / "bin/linux/GenCase_linux64")
    parser.add_argument("--output", type=Path, help="Nuova directory risultati; deve essere assente")
    parser.add_argument("--tmax", type=float, default=1.0, help="Tempo finale")
    parser.add_argument("--tout", type=float, default=0.01, help="Intervallo di output")
    parser.add_argument("--restart-part", type=int, default=50, help="Checkpoint da cui ripartire")
    parser.add_argument("--save-every", type=int, default=10, help="Intervallo PART per i checkpoint")
    parser.add_argument("--atol", type=float, default=1e-8, help="Tolleranza assoluta degli array")
    parser.add_argument("--rtol", type=float, default=1e-6, help="Tolleranza relativa degli array")
    args = parser.parse_args()
    if not all(math.isfinite(v) for v in (args.tmax, args.tout, args.atol, args.rtol)):
        parser.error("Tempi e tolleranze devono essere finiti")
    if args.threads < 1 or args.gpu_id < 0 or args.save_every < 1 or args.tout <= 0:
        parser.error("Thread, intervallo checkpoint e TimeOut devono essere positivi; GPU >= 0")
    if args.restart_part <= 0 or args.restart_part % args.save_every:
        parser.error("restart-part deve essere positivo e multiplo di save-every")
    if args.tmax < (args.restart_part + args.save_every)*args.tout:
        parser.error("tmax deve includere almeno un checkpoint successivo al restart")
    if min(args.atol, args.rtol) < 0:
        parser.error("Le tolleranze devono essere non negative")
    args.solver, args.gencase = args.solver.resolve(), args.gencase.resolve()
    for path in (args.solver, args.gencase):
        if not path.is_file() or not os.access(path, os.X_OK):
            parser.error(f"Eseguibile non disponibile: {path}")
    return args


def main():
    args = parse_args()
    stamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    outdir = (args.output or CASE_DIR / f"restart_test_{stamp}").resolve()
    outdir.mkdir(parents=True, exist_ok=False)
    report = {"status": "RUNNING", "mode": "cpu" if args.cpu else "gpu",
              "options": {key: str(value) if isinstance(value, Path) else value
                          for key, value in vars(args).items()}, "comparisons": []}
    reportfile = outdir / "report.json"
    try:
        inputs = outdir / "input"
        inputs.mkdir()
        tree = ET.parse(CASE_DIR / f"{CASE}_Def.xml")
        # Il vecchio esempio usa 2; il solver attuale accetta un booleano.
        parameter = tree.find("./execution/parameters/parameter[@key='SavePosDouble']")
        if parameter is None:
            raise ValueError("SavePosDouble non trovato nella definizione del caso")
        parameter.set("value", "true")
        definition = inputs / f"{CASE}_Def.xml"
        tree.write(definition, encoding="utf-8", xml_declaration=True)
        run_command([args.gencase, definition.with_suffix(""), inputs / CASE, "-save:all"],
                    outdir / "gencase.log", outdir)
        zones = sorted(path.stem.rsplit("_", 1)[1] for path in inputs.glob(f"{CASE}_vres??.xml"))
        if len(zones) < 2:
            raise RuntimeError("GenCase non ha generato almeno due risoluzioni")
        report["zones"] = zones
        common = [args.solver, "-cpu" if args.cpu else f"-gpu:{args.gpu_id}", "-stable",
                  f"-svextraparts:{args.save_every}", f"-tmax:{args.tmax}", f"-tout:{args.tout}"]
        if args.cpu:
            common.append(f"-ompthreads:{args.threads}")
        continuous, restarted = outdir / "continuous", outdir / "restarted"
        run_command(common + [inputs / CASE, continuous], outdir / "continuous.log", outdir)
        part = args.restart_part
        for zone in zones:
            for path in (continuous / f"data_{zone}" / f"Part_{part:04d}.bi4",
                         continuous / f"data_{zone}" / f"PartVResData_{part:04d}.bi4",
                         continuous / f"restartdata_{zone}" / "InitExtra.bi4",
                         continuous / f"restartdata_{zone}" / f"PartExtra_{part:04d}.bi4"):
                if not path.is_file():
                    raise RuntimeError(f"Checkpoint incompleto: manca {path}")
        run_command(common + [f"-partbegin:{part}", continuous, inputs / CASE, restarted],
                    outdir / "restarted.log", outdir)
        for zone in zones:
            refdir, newdir = continuous / f"data_{zone}", restarted / f"data_{zone}"
            references = sorted(path for path in refdir.glob("Part_*.bi4")
                                if path.stem[5:].isdigit() and int(path.stem[5:]) >= part)
            if not references or int(references[-1].stem[5:]) <= part:
                raise RuntimeError(f"Nessun output successivo al restart per {zone}")
            for reference in references:
                current_part = int(reference.stem[5:])
                pairs = [(reference, newdir / reference.name, True)]
                # Il PART iniziale del restart precede VResInit: confrontare lo
                # stato VRes dai checkpoint successivi, le particelle fin da part.
                if current_part > part and current_part % args.save_every == 0:
                    filename = f"PartVResData_{current_part:04d}.bi4"
                    pairs.append((refdir / filename, newdir / filename, False))
                for reference, resumed, particles in pairs:
                    result = compare_files(reference, resumed, args, particles)
                    report["comparisons"].append(result)
                    state = "PASS" if result["ok"] else "FAIL"
                    print(f"{state} {zone}/{reference.name}: " + "; ".join(result["errors"]), flush=True)
            final_state = particle_item(JbdReader(references[-1]).read())
            if final_state["values"]["TimeStep"] < args.tmax:
                raise RuntimeError(f"La simulazione {zone} si e' fermata prima di tmax")
        report["status"] = "PASS" if all(row["ok"] for row in report["comparisons"]) else "FAIL"
    except (Exception, KeyboardInterrupt) as exc:
        report["status"] = "ERROR"
        report["error"] = str(exc) or "Esecuzione interrotta"
        print(f"\nERRORE: {report['error']}", file=sys.stderr)
    finally:
        reportfile.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
        print(f"\nEsito: {report['status']}\nReport: {reportfile}", flush=True)
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
