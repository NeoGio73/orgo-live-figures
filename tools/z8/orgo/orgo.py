#!/usr/bin/env python3
"""ORCA runner for the orgo-live-figures checks on the Z8 (Chapter 30 IRC reruns + frequency checks).

  python3 orgo.py status                 settings, processor-1 cores, temperatures, progress, time estimate
  python3 orgo.py test [--background]    quick test (3 small jobs), writes results/quick-test.txt
  python3 orgo.py run  [--background]    full run: 2 IRC reruns + 371 frequency checks
  python3 orgo.py stop                   stops this project's runner and its ORCA jobs

Rules built in:
  * every ORCA job is pinned (taskset, or numactl with MEMBIND=yes) to cores of processor PROCESSOR (default 1), one thread per core;
  * %maxcore is set to MAXCORE (2500) in every input;
  * processor temperatures are logged to results/temperatures.csv; at TEMP_LIMIT (95 C) all jobs are ended,
    results/STOPPED_HOT.txt is written, and the runner refuses to start again while that file exists;
  * it refuses to start while any other ORCA run (e.g. comet's) is running on this machine;
  * nothing is ever deleted: finished jobs are skipped, an unfinished job's old output is renamed, not removed.
"""
import csv, glob, json, os, re, shutil, signal, subprocess, sys, time, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
WORK = os.path.join(HERE, "work")
INP = os.path.join(HERE, "inputs")
PIDF = os.path.join(RES, "runner.pid")
RUNNING = os.path.join(RES, "running.json")
HOT = os.path.join(RES, "STOPPED_HOT.txt")
TEMPS = os.path.join(RES, "temperatures.csv")
JOBLOG = os.path.join(RES, "jobs.csv")
SYSCPU = os.environ.get("ORGO_TEST_SYSCPU", "/sys/devices/system/cpu")      # test hooks only
HWMON = os.environ.get("ORGO_TEST_HWMON", "/sys/class/hwmon")
DONE_MARK = "ORCA TERMINATED NORMALLY"
TEST_REF = {"claisen_ts_sp": -270.308189082402}   # Eh, Omen run of Dec 2026 (ORCA 6.1.1)
TEST_TOL = 2e-5                                    # Eh (0.05 kJ/mol)


# ---------------------------------------------------------------- settings
def settings():
    s = {"ORCA": "", "CPUS": "", "IRC_CORES": "6", "MAXCORE": "2500", "TEMP_LIMIT": "95", "LOG_EVERY": "30",
         "EXTRA_PATH": "", "EXTRA_LD_LIBRARY_PATH": "",
         "PROCESSOR": "1", "MEMBIND": "no", "OTHER_ORCA": "refuse"}
    f = os.path.join(HERE, "settings.txt")
    for line in open(f):
        line = line.split("#", 1)[0].strip()
        if "=" in line:
            k, v = line.split("=", 1); s[k.strip().upper()] = v.strip()
    return s


def orca_problem(s):
    p = s["ORCA"]
    if not p: return "ORCA is not set in settings.txt"
    if os.path.realpath(p) == "/usr/bin/orca" or p == "/usr/bin/orca": return "/usr/bin/orca is Ubuntu's screen reader, not quantum-chemistry ORCA"
    if not (os.path.isfile(p) and os.access(p, os.X_OK)): return f"ORCA program not found or not executable: {p}"
    if not glob.glob(os.path.join(os.path.dirname(os.path.realpath(p)), "orca_scf*")):
        return f"no orca_scf* next to {p}: this does not look like the ORCA quantum-chemistry program"
    return None


# ---------------------------------------------------------------- processor 1 cores
def cpu_topology():
    out = []
    for d in glob.glob(os.path.join(SYSCPU, "cpu[0-9]*")):
        n = int(re.sub(r"\D", "", os.path.basename(d)))
        try:
            pkg = int(open(os.path.join(d, "topology", "physical_package_id")).read())
            core = int(open(os.path.join(d, "topology", "core_id")).read())
        except OSError:
            continue
        online = os.path.join(d, "online")
        if os.path.exists(online) and open(online).read().strip() == "0": continue
        out.append((n, pkg, core))
    return sorted(out)


def processor1_cores(s):
    """Cores of the processor named by PROCESSOR (default 1), one hardware thread per physical core."""
    want = int(s.get("PROCESSOR", "1"))
    topo = cpu_topology(); pkg_of = {n: p for n, p, c in topo}
    if s["CPUS"]:
        cpus = []
        for part in s["CPUS"].split(","):
            a, _, b = part.partition("-"); cpus += list(range(int(a), int(b or a) + 1))
    else:
        seen = {}
        for n, p, c in topo:
            if p == want and c not in seen: seen[c] = n       # one hardware thread per physical core
        cpus = sorted(seen.values())
    bad = [c for c in cpus if pkg_of.get(c) != want]
    return cpus, bad, pkg_of


def numa_node(cpus):
    """The NUMA node whose CPU list holds all of cpus, or None."""
    base = os.environ.get("ORGO_TEST_SYSNODE", "/sys/devices/system/node")
    for d in glob.glob(os.path.join(base, "node[0-9]*")):
        try:
            txt = open(os.path.join(d, "cpulist")).read().strip()
        except OSError:
            continue
        have = []
        for part in txt.split(","):
            a, _, b = part.partition("-"); have += list(range(int(a), int(b or a) + 1))
        if set(cpus) <= set(have): return int(re.sub(r"\D", "", os.path.basename(d)))
    return None


def node_memory_gb(node):
    try:
        t = open(f"/sys/devices/system/node/node{node}/meminfo").read()
        tot = int(re.search(r"MemTotal:\s+(\d+)", t).group(1)) / 1048576; free = int(re.search(r"MemFree:\s+(\d+)", t).group(1)) / 1048576
        return tot, free
    except (OSError, AttributeError):
        return None


# ---------------------------------------------------------------- temperatures
def read_temps():
    """{label: degC} for every coretemp sensor, labels like 'Package id 1', 'Core 4'."""
    t = {}
    for d in glob.glob(os.path.join(HWMON, "hwmon*")):
        try: name = open(os.path.join(d, "name")).read().strip()
        except OSError: continue
        if name != "coretemp": continue
        for inp in glob.glob(os.path.join(d, "temp*_input")):
            lab = inp.replace("_input", "_label")
            try:
                label = open(lab).read().strip() if os.path.exists(lab) else os.path.basename(inp)
                pkg = None
                # coretemp numbers its hwmon per package; record which package the core belongs to
                for l in glob.glob(os.path.join(d, "temp*_label")):
                    m = re.match(r"Package id (\d+)", open(l).read().strip())
                    if m: pkg = m.group(1)
                key = label if label.startswith("Package") else f"P{pkg} {label}"
                t[key] = int(open(inp).read()) / 1000.0
            except (OSError, ValueError):
                continue
    return t


def log_temps(mode):
    t = read_temps()
    pk = {k: v for k, v in t.items() if k.startswith("Package")}
    row = [time.strftime("%Y-%m-%d %H:%M:%S"), mode, pk.get("Package id 0", ""), pk.get("Package id 1", ""),
           max([v for k, v in t.items() if k.startswith("P1 ")] or [""]) if any(k.startswith("P1 ") for k in t) else "",
           max(t.values()) if t else ""]
    new = not os.path.exists(TEMPS)
    with open(TEMPS, "a", newline="") as f:
        w = csv.writer(f)
        if new: w.writerow(["time", "mode", "package0_C", "package1_C", "hottest_core_processor1_C", "hottest_any_C"])
        w.writerow(row)
    return max(t.values()) if t else None


def max_temp_logged(mode=None, since=None):
    if not os.path.exists(TEMPS): return None
    hi = None
    for r in csv.DictReader(open(TEMPS)):
        if mode and r["mode"] != mode: continue
        if since and r["time"] < since: continue
        try: v = float(r["hottest_any_C"])
        except ValueError: continue
        hi = v if hi is None else max(hi, v)
    return hi


# ---------------------------------------------------------------- other ORCA runs
def proc_children():
    kids = {}
    for p in glob.glob("/proc/[0-9]*"):
        try:
            st = open(p + "/stat").read(); ppid = int(st.rsplit(")", 1)[1].split()[1])
            kids.setdefault(ppid, []).append(int(os.path.basename(p)))
        except (OSError, ValueError, IndexError):
            continue
    return kids


def orca_processes(s):
    """[(pid, exe, cwd)] for every process whose program lives in the ORCA folder."""
    odir = os.path.dirname(os.path.realpath(s["ORCA"])) if s["ORCA"] else None
    out = []
    if not odir: return out
    for p in glob.glob("/proc/[0-9]*"):
        try:
            exe = os.path.realpath(os.readlink(p + "/exe")); cwd = os.path.realpath(os.readlink(p + "/cwd"))
        except OSError:
            continue
        if exe.startswith(odir + os.sep):
            out.append((int(os.path.basename(p)), exe, cwd))
    return out


def foreign_orca(s):
    return [x for x in orca_processes(s) if not x[2].startswith(HERE + os.sep) and x[2] != HERE]


def foreign_blocking(s, cores):
    """Other ORCA processes that stop this run: all of them, unless OTHER_ORCA=allow_on_other_processor, in which case
    only those whose allowed CPUs overlap this run's processor (an unpinned process overlaps)."""
    f = foreign_orca(s)
    if s.get("OTHER_ORCA", "refuse") != "allow_on_other_processor": return f
    return [x for x in f if set(allowed_cpus(x[0]) or cores) & set(cores)]


def allowed_cpus(pid):
    try:
        for line in open(f"/proc/{pid}/status"):
            if line.startswith("Cpus_allowed_list"):
                out = []
                for part in line.split(":", 1)[1].strip().split(","):
                    a, _, b = part.partition("-"); out += list(range(int(a), int(b or a) + 1))
                return out
    except OSError:
        pass
    return None


# ---------------------------------------------------------------- jobs
def jobs_for(mode, s):
    nirc = int(s["IRC_CORES"])
    if mode == "test":
        return [dict(name="claisen_ts_sp", kind="sp", nprocs=nirc, inp=os.path.join(INP, "test", "claisen_ts_sp.inp"),
                     aux=[os.path.join(INP, "irc", "claisen.xyz")], natoms=14),
                dict(name="acid__MeOH", kind="freq", nprocs=1, inp=os.path.join(INP, "freq", "acid__MeOH.inp"), aux=[], natoms=6),
                dict(name="sub11__MeCl_w", kind="freq", nprocs=1, inp=os.path.join(INP, "freq", "sub11__MeCl_w.inp"), aux=[], natoms=5),
                dict(name="ring4__cyclohexane", kind="freq", nprocs=1, inp=os.path.join(INP, "freq", "ring4__cyclohexane.inp"), aux=[], natoms=18)]
    js = []
    for stem in ("claisen", "dmcb_conrot"):
        if not os.path.exists(os.path.join(INP, "irc", f"{stem}_irc.inp")): continue
        js.append(dict(name=f"{stem}_irc", kind="irc", nprocs=nirc, inp=os.path.join(INP, "irc", f"{stem}_irc.inp"),
                       aux=[os.path.join(INP, "irc", f"{stem}.xyz"), os.path.join(INP, "irc", f"{stem}.hess")],
                       natoms=14 if stem == "claisen" else 16))
    for m in json.load(open(os.path.join(INP, "freq", "manifest.json"))):
        js.append(dict(name=m["job"], kind="freq", nprocs=1, inp=os.path.join(INP, "freq", m["job"] + ".inp"), aux=[], natoms=m["natoms"]))
    return js


def prepare(job, mode, s):
    d = os.path.join(WORK, mode, job["name"]); os.makedirs(d, exist_ok=True)
    text = open(job["inp"]).read()
    text = re.sub(r"%pal\s+nprocs\s+\d+\s+end", f"%pal nprocs {job['nprocs']} end", text)
    text = re.sub(r"%maxcore\s+\d+", f"%maxcore {s['MAXCORE']}", text)
    if job["nprocs"] == 1: text = re.sub(r"%pal\s+nprocs\s+1\s+end\n?", "", text)
    open(os.path.join(d, job["name"] + ".inp"), "w").write(text)
    for a in job["aux"]:
        dst = os.path.join(d, os.path.basename(a))
        if not os.path.exists(dst): shutil.copy2(a, dst)
    return d


def out_path(job, mode): return os.path.join(WORK, mode, job["name"], job["name"] + ".out")


def finished(job, mode):
    p = out_path(job, mode)
    if not os.path.exists(p): return False
    with open(p, "rb") as f:
        f.seek(max(0, os.path.getsize(p) - 4000)); return DONE_MARK in f.read().decode("utf-8", "ignore")


def job_env(s):
    env = dict(os.environ)
    odir = os.path.dirname(os.path.realpath(s["ORCA"]))
    env["PATH"] = os.pathsep.join(x for x in [odir, s["EXTRA_PATH"], env.get("PATH", "")] if x)
    env["LD_LIBRARY_PATH"] = os.pathsep.join(x for x in [odir, s["EXTRA_LD_LIBRARY_PATH"], env.get("LD_LIBRARY_PATH", "")] if x)
    env["OMPI_MCA_hwloc_base_binding_policy"] = "none"   # MPI ranks keep the taskset core list instead of re-binding
    env["OMP_NUM_THREADS"] = "1"
    return env


def start_job(job, mode, s, cores):
    d = prepare(job, mode, s)
    out = out_path(job, mode)
    if os.path.exists(out):                       # unfinished earlier attempt: keep it under a new name
        k = 1
        while os.path.exists(f"{out}.attempt{k}"): k += 1
        os.rename(out, f"{out}.attempt{k}")
    if s.get("MEMBIND", "no") == "yes":            # cores and memory of this processor's NUMA node only
        cmd = ["numactl", f"--membind={numa_node(cores)}", f"--physcpubind={','.join(map(str, cores))}", os.path.realpath(s["ORCA"]), job["name"] + ".inp"]
    else:
        cmd = ["taskset", "-c", ",".join(map(str, cores)), os.path.realpath(s["ORCA"]), job["name"] + ".inp"]
    fo = open(out, "w"); fe = open(os.path.join(d, job["name"] + ".err"), "a")
    p = subprocess.Popen(cmd, cwd=d, stdout=fo, stderr=fe, env=job_env(s), start_new_session=True)
    return p, fo, fe


def kill_group(pid, sig):
    try: os.killpg(pid, sig)
    except (ProcessLookupError, PermissionError): pass


def joblog(row):
    new = not os.path.exists(JOBLOG)
    with open(JOBLOG, "a", newline="") as f:
        w = csv.writer(f)
        if new: w.writerow(["time", "mode", "job", "kind", "cores", "status", "minutes", "natoms"])
        w.writerow(row)


# ---------------------------------------------------------------- output parsing
def parse_out(path):
    r = {"energies": [], "imag": None, "lowest": None, "irc_max_iter": False}
    if not os.path.exists(path): return r
    s = open(path, errors="ignore").read()
    r["energies"] = [float(x) for x in re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", s)]
    blocks = re.findall(r"VIBRATIONAL FREQUENCIES\s*\n-+\n(.*?)\n\s*\n-+\s*\nNORMAL MODES", s, re.S)
    if blocks:
        fr = [float(x) for x in re.findall(r"^\s*\d+:\s+(-?\d+\.\d+)\s+cm", blocks[-1], re.M)]
        nz = [f for f in fr if abs(f) > 1e-6]
        r["imag"] = sum(1 for f in nz if f < 0); r["lowest"] = min(nz) if nz else None
    r["irc_max_iter"] = "MAXIMUM NUMBER OF ITERATIONS REACHED" in s
    return r


# ---------------------------------------------------------------- estimate
def estimate(s, mode_done="test"):
    """Rough wall-time estimate for the full run from finished jobs (quick test and any full-run jobs)."""
    rows = list(csv.DictReader(open(JOBLOG))) if os.path.exists(JOBLOG) else []
    fr = [r for r in rows if r["kind"] == "freq" and r["status"] == "done" and float(r["minutes"]) > 0]
    sp = [r for r in rows if r["kind"] in ("sp", "irc") and r["status"] == "done"]
    if not fr: return None
    # freq cost per job ~ a + b * natoms^3 (rough), fitted to the finished frequency jobs
    xs = [float(r["natoms"]) ** 3 for r in fr]; ys = [float(r["minutes"]) for r in fr]
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n; sxx = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx if sxx > 0 else 0.0
    if b <= 0: a, b = 0.0, my / mx
    else: a = max(0.0, my - b * mx)
    man = json.load(open(os.path.join(INP, "freq", "manifest.json")))
    done = {r["job"] for r in rows if r["mode"] == "run" and r["status"] == "done"}
    left = [m for m in man if m["job"] not in done]
    cores, _, _ = processor1_cores(s); nirc = int(s["IRC_CORES"])
    nirc_jobs = sum(1 for j in jobs_for("run", s) if j["kind"] == "irc")
    free_for_freq = max(1, len(cores) - nirc_jobs * nirc)
    freq_h = sum(a + b * m["natoms"] ** 3 for m in left) / free_for_freq / 60
    sp_min = None
    for r in sp:
        if r["job"] == "claisen_ts_sp": sp_min = float(r["minutes"])
    irc = None
    if sp_min:
        step = sp_min * 1.4                       # one IRC step ~ an energy + gradient
        irc = (step * 2 * 150 / 60, step * 2 * 500 / 60)   # both directions: 150 or the full 500 steps each
    return {"freq_hours": freq_h, "irc_hours": irc, "freq_cores": free_for_freq}


# ---------------------------------------------------------------- runner
def alive(pid):
    try: os.kill(pid, 0); return True
    except (ProcessLookupError, PermissionError): return False


def runner_pid():
    try:
        pid = int(open(PIDF).read().split()[0]); return pid if alive(pid) else None
    except (OSError, ValueError, IndexError):
        return None


def prechecks(s, mode):
    os.makedirs(RES, exist_ok=True)
    if os.path.exists(HOT):
        return f"{HOT} exists: a run was ended at the temperature limit. The runner will not start again; tell John."
    p = runner_pid()
    if p: return f"this project's runner is already running (pid {p})"
    e = orca_problem(s)
    if e: return e
    cores, bad, _ = processor1_cores(s)
    if bad: return f"CPUs {bad} are not on processor {s.get('PROCESSOR', '1')}"
    if not cores: return "no cores found on the chosen processor"
    if mode == "run" and any(j["kind"] == "irc" for j in jobs_for("run", s)) and len(cores) < 2 * int(s["IRC_CORES"]) + 1:
        return f"processor 1 has {len(cores)} cores; need more than 2 x IRC_CORES"
    if not read_temps(): return "no coretemp temperature sensors found (is the coretemp module loaded?); not starting without them"
    if shutil.which("taskset") is None: return "taskset not found (package util-linux)"
    if s.get("MEMBIND", "no") == "yes":
        if shutil.which("numactl") is None: return "MEMBIND=yes but numactl is not installed (sudo apt install numactl)"
        if numa_node(cores) is None: return f"no single NUMA node holds cores {cores}; cannot bind memory"
    f = foreign_blocking(s, cores)
    if f:
        return "another ORCA run is active on this machine" + (" and may use this processor's cores" if s.get("OTHER_ORCA") == "allow_on_other_processor" else "") + \
               ", so this one will not start:\n" + "\n".join(f"  pid {p}  {e}  in {c}" for p, e, c in f[:10])
    return None


def run(mode):
    s = settings()
    err = prechecks(s, mode)
    if err: print("NOT STARTED:", err); sys.exit(2)
    open(PIDF, "w").write(f"{os.getpid()} {mode} {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    t_start = time.strftime("%Y-%m-%d %H:%M:%S")
    cores, _, _ = processor1_cores(s)
    free = list(cores)
    queue = [j for j in jobs_for(mode, s)]
    running = {}   # name -> (job, popen, fo, fe, cores, t0)
    limit = float(s["TEMP_LIMIT"]); every = float(s["LOG_EVERY"]); last_log = 0
    stopping = {"why": None}

    def on_term(sig, frm): stopping["why"] = "stop requested"
    signal.signal(signal.SIGTERM, on_term); signal.signal(signal.SIGINT, on_term)

    def save_running():
        json.dump({n: {"pid": v[1].pid, "cores": v[4], "since": v[5]} for n, v in running.items()}, open(RUNNING, "w"))

    print(f"[{t_start}] {mode} started on processor-{s.get('PROCESSOR', '1')} cores {cores}" + (f", memory bound to NUMA node {numa_node(cores)}" if s.get('MEMBIND') == 'yes' else ''), flush=True)
    while True:
        now = time.time()
        if now - last_log >= every:
            hi = log_temps(mode); last_log = now
            if hi is not None and hi >= limit:
                stopping["why"] = f"temperature {hi:.0f} C reached the {limit:.0f} C limit"
                open(HOT, "w").write(f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {stopping['why']}; all ORCA jobs of this project ended.\n"
                                     "Do not start again; tell John. Delete this file only on his say-so.\n")
        if stopping["why"]:
            for n, (job, p, fo, fe, c, t0) in running.items(): kill_group(p.pid, signal.SIGTERM)
            t_end = time.time() + 30
            while time.time() < t_end and any(v[1].poll() is None for v in running.values()): time.sleep(1)
            for n, (job, p, fo, fe, c, t0) in running.items():
                if p.poll() is None: kill_group(p.pid, signal.SIGKILL)
                joblog([time.strftime("%Y-%m-%d %H:%M:%S"), mode, n, job["kind"], len(c), "stopped", f"{(time.time()-t0)/60:.2f}", job["natoms"]])
            print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] STOPPED: {stopping['why']}", flush=True)
            running.clear(); save_running(); break
        # finished jobs
        for n in list(running):
            job, p, fo, fe, c, t0 = running[n]
            if p.poll() is not None:
                fo.close(); fe.close(); free += c; free.sort()
                st = "done" if finished(job, mode) else "failed"
                joblog([time.strftime("%Y-%m-%d %H:%M:%S"), mode, n, job["kind"], len(c), st, f"{(time.time()-t0)/60:.2f}", job["natoms"]])
                print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {n}: {st} after {(time.time()-t0)/60:.1f} min", flush=True)
                del running[n]
        # start jobs that fit (in order, smaller jobs may fill gaps)
        for job in list(queue):
            if finished(job, mode):
                queue.remove(job); continue
            if job["nprocs"] <= len(free):
                c, free = free[:job["nprocs"]], free[job["nprocs"]:]
                p, fo, fe = start_job(job, mode, s, c)
                running[job["name"]] = (job, p, fo, fe, c, time.time()); queue.remove(job)
                print(f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {job['name']}: started on cores {c}", flush=True)
        save_running()
        if not queue and not running: break
        time.sleep(3)
    log_temps(mode)
    report(mode, s, t_start, stopped=stopping["why"])
    try: os.remove(PIDF)
    except OSError: pass


def report(mode, s, t_start, stopped=None):
    rows = [r for r in csv.DictReader(open(JOBLOG))] if os.path.exists(JOBLOG) else []
    hi = max_temp_logged(mode, t_start)
    if mode == "test":
        L = [f"Quick test, {t_start}" + (f"  (STOPPED: {stopped})" if stopped else ""), "",
             f"{'job':<20}{'cores':>6}{'minutes':>9}  {'result':<66}{'check':>6}"]
        ok = True
        for job in jobs_for("test", s):
            r = parse_out(out_path(job, "test")); last = [x for x in rows if x["mode"] == "test" and x["job"] == job["name"]]
            mins = last[-1]["minutes"] if last else "-"; fin = finished(job, "test")
            if job["name"] in TEST_REF:
                ref = TEST_REF[job["name"]]; e = r["energies"][-1] if r["energies"] else None
                good = fin and e is not None and abs(e - ref) <= TEST_TOL
                res = f"E = {e:.9f} Eh, reference {ref:.9f}, diff {((e-ref) if e is not None else float('nan')):+.1e}" if e is not None else "no energy"
            else:
                good = fin and r["imag"] is not None
                res = (f"finished; {r['imag']} imaginary frequencies, lowest {r['lowest']:.1f} cm-1" if good else "did not finish")
            ok &= good
            L.append(f"{job['name']:<20}{job['nprocs']:>6}{mins:>9}  {res:<66}{'PASS' if good else 'FAIL':>6}")
        L += ["", f"Overall: {'PASS' if ok and not stopped else 'FAIL'}",
              f"Highest processor temperature during the test: {hi if hi is not None else '-'} C (limit {s['TEMP_LIMIT']} C)"]
        est = estimate(s)
        if est:
            L.append(f"Predicted full run (rough): frequency checks about {est['freq_hours']:.1f} h on {est['freq_cores']} cores, running beside the IRCs;")
            if est["irc_hours"]:
                L.append(f"  each IRC rerun on {s['IRC_CORES']} cores about {est['irc_hours'][0]:.0f} h if it needs 150 steps per direction, "
                         f"up to {est['irc_hours'][1]:.0f} h if it uses all 500. The two IRCs run side by side.")
        open(os.path.join(RES, "quick-test.txt"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
    else:
        with open(os.path.join(RES, "summary.csv"), "w", newline="") as f:
            w = csv.writer(f); w.writerow(["job", "kind", "finished", "final_energy_Eh", "n_imaginary", "lowest_freq_cm-1", "irc_hit_max_iter", "n_energies"])
            for job in jobs_for("run", s):
                r = parse_out(out_path(job, "run"))
                w.writerow([job["name"], job["kind"], finished(job, "run"), r["energies"][-1] if r["energies"] else "",
                            "" if r["imag"] is None else r["imag"], "" if r["lowest"] is None else f"{r['lowest']:.1f}",
                            r["irc_max_iter"] if job["kind"] == "irc" else "", len(r["energies"])])
        z = os.path.join(RES, "orgo-z8-results.zip")
        with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED) as zf:
            for p in glob.glob(os.path.join(WORK, "run", "*", "*")):
                if re.search(r"\.(out|xyz|hess|inp|err)$|\.out\.attempt\d+$", p):
                    zf.write(p, os.path.relpath(p, HERE))
            for p in (JOBLOG, TEMPS, os.path.join(RES, "summary.csv")):
                if os.path.exists(p): zf.write(p, os.path.relpath(p, HERE))
        print(f"Full run {'ended: ' + stopped if stopped else 'finished'}. Highest temperature {hi} C.\nResults: {z}")


def status():
    s = settings(); os.makedirs(RES, exist_ok=True)
    print("ORCA program:", s["ORCA"] or "(not set)", "|", orca_problem(s) or "OK")
    cores, bad, pkg = processor1_cores(s)
    P = s.get("PROCESSOR", "1")
    print(f"Processor-{P} cores used ({len(cores)}): {cores}")
    print("  package of each:", {c: pkg.get(c) for c in cores}, "->", f"all on processor {P}" if cores and not bad else f"NOT ALL on processor {P}: {bad}")
    node = numa_node(cores) if cores else None
    mem = node_memory_gb(node) if node is not None else None
    print(f"NUMA node {node}; memory binding {'ON (numactl --membind)' if s.get('MEMBIND') == 'yes' else 'off'}" +
          (f"; node memory {mem[1]:.1f} GB free of {mem[0]:.1f} GB" if mem else ""))
    need = len(cores) * float(s["MAXCORE"]) / 1024
    print(f"  memory the jobs may use at most: {need:.0f} GB ({len(cores)} cores x %maxcore {s['MAXCORE']} MB)")
    du = shutil.disk_usage(HERE); print(f"Disk: {du.free / 1e9:.0f} GB free where this project is")
    print(f"%maxcore {s['MAXCORE']} | IRC jobs {s['IRC_CORES']} cores each | temperature limit {s['TEMP_LIMIT']} C")
    t = read_temps()
    print("Temperatures now:", ", ".join(f"{k} {v:.0f} C" for k, v in sorted(t.items()) if k.startswith("Package")) or "NO SENSORS FOUND")
    if os.path.exists(HOT): print("STOPPED_HOT:", open(HOT).read().strip())
    f = foreign_orca(s) if s["ORCA"] else []
    if f:
        print(f"Other ORCA processes running (not this project): {len(f)}, e.g. pid {f[0][0]} in {f[0][2]}")
        for p_, e_, c_ in f[:3]:
            al_ = allowed_cpus(p_) or []
            print(f"  pid {p_}: allowed CPUs {al_[:6]}{'...' if len(al_) > 6 else ''} -> " + ("overlaps this run's cores" if set(al_) & set(cores) else "none of this run's cores"))
        if cores: print("  OTHER_ORCA setting:", s.get("OTHER_ORCA", "refuse"), "->", "blocks this run" if foreign_blocking(s, cores) else "does not block this run")
    pid = runner_pid()
    mode = open(PIDF).read().split()[1] if pid else None
    print("Runner:", f"running, mode {mode}, pid {pid}" if pid else "not running")
    if pid and os.path.exists(RUNNING):
        kids = proc_children()
        for n, v in json.load(open(RUNNING)).items():
            stack, allp = [v["pid"]], []
            while stack:
                q = stack.pop(); allp.append(q); stack += kids.get(q, [])
            al = set()
            for q in allp: al |= set(allowed_cpus(q) or [])
            okp = al and al <= set(cores)
            print(f"  {n}: cores {v['cores']}, {len(allp)} processes, allowed CPUs {sorted(al)} -> {'pinned to processor ' + s.get('PROCESSOR', '1') if okp else 'CHECK PINNING'}")
    rows = list(csv.DictReader(open(JOBLOG))) if os.path.exists(JOBLOG) else []
    for m in ("test", "run"):
        js = jobs_for(m, s); d = sum(1 for j in js if finished(j, m))
        fails = sorted({r["job"] for r in rows if r["mode"] == m and r["status"] == "failed"} - {j["name"] for j in js if finished(j, m)})
        print(f"{m}: {d}/{len(js)} jobs finished" + (f"; failed so far: {', '.join(fails[:8])}{' ...' if len(fails) > 8 else ''}" if fails else ""))
    hi = max_temp_logged()
    print("Highest temperature logged:", f"{hi} C" if hi is not None else "-")
    est = estimate(s)
    if est:
        print(f"Estimate: frequency checks left about {est['freq_hours']:.1f} h" +
              (f"; each IRC {est['irc_hours'][0]:.0f}-{est['irc_hours'][1]:.0f} h (150-500 steps per direction)" if est["irc_hours"] else ""))
    if os.path.exists(TEMPS):
        print("Last temperature rows:"); print("".join(open(TEMPS).readlines()[-3:]).rstrip())


def stop():
    pid = runner_pid()
    if not pid: print("runner not running"); return
    os.kill(pid, signal.SIGTERM); print(f"stop sent to runner {pid}; it ends its ORCA jobs within about 30 s")


def main():
    a = sys.argv[1:]
    if not a or a[0] not in ("status", "test", "run", "stop"): print(__doc__); sys.exit(1)
    cmd = a[0]
    if cmd == "status": return status()
    if cmd == "stop": return stop()
    if "--background" in a:
        s = settings(); err = prechecks(s, cmd)
        if err: print("NOT STARTED:", err); sys.exit(2)
        log = open(os.path.join(RES, "runner.log"), "a")
        p = subprocess.Popen([sys.executable, os.path.abspath(__file__), cmd], cwd=HERE, stdout=log, stderr=log,
                             stdin=subprocess.DEVNULL, start_new_session=True)
        print(f"{cmd} started in the background (pid {p.pid}); log: results/runner.log; check with: python3 orgo.py status")
        return
    run(cmd)


if __name__ == "__main__":
    main()
