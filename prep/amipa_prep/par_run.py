#!/usr/bin/env python3
"""互いに依存しないコマンドを同時に流す（2026-11-25 genes-down）。

使い方: par_run.py <cmd1 ...> ::: <cmd2 ...> [::: ...]

genes 段の後段では、gsearch_build・genelof_build・genevar_build が互いの出力を読まない（どれも .genes を読むだけで書かない）ので、
順に流す代わりに同時に流す。各コマンドの出力は一時ファイルに溜め、全部が終わってからコマンドの順にまとめて出す（ログが混ざらない）。
どれかが失敗したら残りを止め、その終了コードで終わる。子は fork でなく exec した別のプロセス（subprocess）なので、
親（この小さなプロセス）の仮想メモリを子が数え直すことはない。
"""
import os, shlex, signal, subprocess, sys, tempfile, time


def main(argv):
    cmds = [[]]
    for t in argv:
        if t == ":::": cmds.append([])
        else: cmds[-1].append(t)
    cmds = [c for c in cmds if c]
    if not cmds: sys.exit("par_run.py: コマンドが無い")
    t0 = time.time(); procs = []
    for c in cmds:
        f = tempfile.TemporaryFile()
        procs.append((c, subprocess.Popen(c, stdout=f, stderr=subprocess.STDOUT), f))
    print(f"[par_run] {len(cmds)} 本を同時に: " + " / ".join(os.path.basename(c[1]) if len(c) > 1 else c[0] for c in cmds), flush=True)
    rc = 0; done = {}
    while len(done) < len(procs):
        for i, (c, p, f) in enumerate(procs):
            if i in done: continue
            r = p.poll()
            if r is None: continue
            done[i] = (r, time.time() - t0)
            if r != 0 and rc == 0:
                rc = r
                for j, (_, q, _) in enumerate(procs):
                    if j not in done and q.poll() is None: q.send_signal(signal.SIGTERM)
        time.sleep(0.2)
    for i, (c, p, f) in enumerate(procs):
        r, dt = done[i]
        print(f"==== [par_run] {shlex.join(c)}（終了 {r}、{dt:.1f}s）", flush=True)
        f.seek(0)
        while True:
            b = f.read(1 << 20)
            if not b: break
            sys.stdout.buffer.write(b)
        sys.stdout.flush(); f.close()
    sys.exit(rc)


if __name__ == "__main__":
    main(sys.argv[1:])
