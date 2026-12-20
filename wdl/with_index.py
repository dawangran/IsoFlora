"""Add both BuildIsoPrepIndex outputs to a FASTQ workflow input JSON."""
import argparse
import json
import sys
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path, help="IsoFloraAnalysis or IsoPrepAnalysis FASTQ input JSON")
    parser.add_argument("outputs", type=Path, help="BuildIsoPrepIndex output JSON from miniwdl or Cromwell")
    args = parser.parse_args()
    inputs = json.loads(args.inputs.read_text(encoding="utf-8"))
    result = json.loads(args.outputs.read_text(encoding="utf-8"))
    if not isinstance(inputs, dict) or not isinstance(result, dict):
        parser.error("Both JSON files must contain objects")
    outputs = result.get("outputs", result)
    names = [w + "." for w in ("IsoFloraAnalysis", "IsoPrepAnalysis") if inputs.get(w + ".FastqFile")]
    if len(names) != 1:
        parser.error("Provide inputs for one FASTQ workflow")
    prefix = names[0]
    if not inputs.get(prefix + "IsoPrepWheel") or not inputs.get(prefix + "Ref"):
        parser.error("Provide Ref and the perf.6 IsoPrepWheel in your FASTQ inputs")
    for key in ("MapIndex", "MapManifest"):
        value = outputs.get("BuildIsoPrepIndex." + key) if isinstance(outputs, dict) else None
        if not isinstance(value, str) or not value.strip():
            parser.error("Missing BuildIsoPrepIndex." + key)
        inputs[prefix + key] = value
    json.dump(inputs, sys.stdout, indent=2, ensure_ascii=False)
    print()


if __name__ == "__main__":
    main()
