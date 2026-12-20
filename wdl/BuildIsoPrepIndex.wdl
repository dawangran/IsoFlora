version 1.0

# Build once for each reference and minimap2 version. Supply both outputs to IsoPrep or IsoFlora.
workflow BuildIsoPrepIndex {
  input {
    File Ref
    File IsoPrepWheel
    Int Cpu = 8
    Int Mem = 32
    Int DiskGB = 64
    String DockerImage = "dawang02/isoflora:0.1.2"
  }
  call build {
    input:
      ref = Ref, wheel = IsoPrepWheel, cpu = Cpu, mem = Mem, disk_gb = DiskGB, image = DockerImage
  }
  output {
    File MapIndex = build.mmi
    File MapManifest = build.metadata
  }
}

task build {
  input {
    File ref
    File wheel
    Int cpu
    Int mem
    Int disk_gb
    String image
  }
  command <<<
    set -eu
    python - "~{write_json([ref, wheel])}" <<'PY'
    import hashlib
    import json
    import os
    import subprocess
    import sys
    from pathlib import Path

    ref, wheel = json.loads(Path(sys.argv[1]).read_text())
    if min(~{cpu}, ~{mem}, ~{disk_gb}) < 1:
        raise SystemExit("Cpu, Mem and DiskGB must be positive")
    if hashlib.sha256(Path(wheel).read_bytes()).hexdigest() != "720f793c5966077ff08e121b77a4045cc7b3ae751eda307550558cb3e7724405":
        raise SystemExit("IsoPrepWheel must be the bundled IsoPrep perf.6 wheel")
    package = Path("isoprep-0.2.0rc3+perf.6-py3-none-any.whl")
    package.symlink_to(Path(wheel).resolve(strict=True))
    target = Path("python").absolute()
    subprocess.run([sys.executable, "-m", "pip", "install", "--no-index", "--no-deps", "--no-cache-dir",
                    "--no-compile", "--target", str(target), str(package)], check=True)
    os.environ["PYTHONPATH"] = str(target)
    subprocess.run([sys.executable, "-m", "IsoPrep.reference_index", "--ref", ref, "--out-dir", "reference",
                    "--threads", "~{cpu}"], check=True)
    PY
  >>>
  runtime {
    docker: image
    cpu: cpu
    memory: "~{mem} GiB"
    disks: "local-disk ~{disk_gb} SSD"
    docker_url: image  # !UnknownRuntimeKey
    req_cpu: cpu  # !UnknownRuntimeKey
    req_memory: "~{mem}Gi"  # !UnknownRuntimeKey
  }
  output {
    File mmi = "reference/genome.mmi"
    File metadata = "reference/genome.mmi.json"
  }
}
