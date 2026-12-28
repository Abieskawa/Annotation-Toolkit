import argparse
import subprocess
from pathlib import Path


def run(cmd, log):
    print("[CMD]", " ".join(map(str, cmd)), flush=True)
    with open(log, "w") as f:
        subprocess.run(cmd, check=True, stdout=f, stderr=subprocess.STDOUT)


def find_fastq(raw, name):
    for ext in [".fastq.gz", ".fq.gz", ".fastq", ".fq"]:
        f = raw / f"{name}{ext}"
        if f.is_file() and f.stat().st_size > 0:
            return f
    raise FileNotFoundError(f"Missing FASTQ for {name} in {raw}")



def illumina_csv(raw, illumina_ids):
    files = []
    for srr in illumina_ids.split(","):
        srr = srr.strip()
        files.append(find_fastq(raw, f"{srr}_1"))
        files.append(find_fastq(raw, f"{srr}_2"))
    return ",".join(map(str, files))


def rc(seq):
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]



def process_fastq_mode(pb, label, illumina_ids, args):
    raw = Path(args.raw)
    outdir = Path(args.outdir)

    trim_dir = outdir / "01_trimmed_RNA_PacBio"
    lordec_dir = outdir / "02_lordec_corrected_RNA_PacBio"
    logs = outdir / "logs"

    for d in [trim_dir, lordec_dir, logs]:
        d.mkdir(parents=True, exist_ok=True)

    pb_fq = find_fastq(raw, pb)
    pass1_out = trim_dir / f"{pb}.pass1.fastq.gz"
    trim_out = trim_dir / f"{pb}.trimmed.fastq.gz"

    print(f"\n[{pb}] {label} [mode: fastq]", flush=True)
    print(f"PacBio FASTQ : {pb_fq}", flush=True)

    # Pass 1 — normalize orientation with --revcomp; trim 5' primer.
    # Strict mode: discard reads missing it. Pilot mode: keep all reads.
    pass1_cmd = [
        "cutadapt",
        "--revcomp",
        "-g", args.primer5,
        "-j", str(args.threads),
        "-o", str(pass1_out),
    ]
    if args.strict:
        pass1_cmd.append("--discard-untrimmed")
    pass1_cmd.append(str(pb_fq))
    run(pass1_cmd, logs / f"{pb}.cutadapt_pass1.log")

    if not pass1_out.is_file() or pass1_out.stat().st_size == 0:
        raise FileNotFoundError(f"cutadapt pass 1 produced no output: {pass1_out}")

    # Pass 2 — trim 3' primer + optional poly-A tail.
    # Strict mode: discard reads missing the 3' primer. Pilot mode: keep all reads.
    pass2_cmd = [
        "cutadapt",
        "-a", rc(args.primer3),
        "-j", str(args.threads),
    ]
    if args.strict:
        pass2_cmd.append("--discard-untrimmed")
    if args.poly_a:
        pass2_cmd.append("--poly-a")
    if args.min_len:
        pass2_cmd += ["--minimum-length", str(args.min_len)]

    pass2_cmd += ["-o", str(trim_out), str(pass1_out)]
    run(pass2_cmd, logs / f"{pb}.cutadapt_pass2.log")
    pass1_out.unlink(missing_ok=True)

    if not trim_out.is_file() or trim_out.stat().st_size == 0:
        raise FileNotFoundError(f"cutadapt pass 2 produced no output: {trim_out}")

    print(f"Trimmed output : {trim_out}", flush=True)

    if args.run_lordec:
        sr_fq = illumina_csv(raw, illumina_ids)
        lordec_out = lordec_dir / f"{pb}.lordec.corrected.fasta"

        run([
            args.lordec_bin,
            "-i", str(trim_out),
            "-2", sr_fq,
            "-o", str(lordec_out),
            "-T", str(args.threads),
            "-k", str(args.kmer),
            "-s", str(args.solid),
        ], logs / f"{pb}.lordec.log")

        print(f"[DONE] {lordec_out}", flush=True)
    else:
        print(f"[DONE] {trim_out}", flush=True)



def main():
    p = argparse.ArgumentParser(
        description=(
            "Iso-Seq preprocessing without clustering: cutadapt primer trimming "
            "(fastq mode) or lima + isoseq refine (pacbio-bam mode), with optional "
            "LoRDEC polishing."
        )
    )

    p.add_argument("-s", "--samples", required=True,
                   help="TSV: <PacBio_ID>\\t<label>\\t<Illumina_SRR1,SRR2,...>")
    p.add_argument("-r", "--raw", required=True,
                   help="Directory containing raw FASTQ or CCS BAM files")
    p.add_argument("-o", "--outdir", required=True)

    p.add_argument("-t", "--threads", type=int, required=True)
    p.add_argument("--primer5", required=True, help="5' primer sequence")
    p.add_argument("--primer3", required=True, help="3' primer sequence")

    # cutadapt options
    p.add_argument("--strict", action="store_true",
                   help="Strict full-length mode: discard reads missing either primer. "
                        "Default (pilot mode): trim primers if found, keep all reads.")
    p.add_argument("--poly-a", action="store_true",
                   help="Trim poly-A tails after 3' primer (cutadapt --poly-a)")

    p.add_argument("--min-len", type=int, default=0,
                   help="Discard trimmed reads shorter than this length (default: no filter)")

    # LoRDEC options
    p.add_argument("--run-lordec", action="store_true",
                   help="Run LoRDEC short-read correction after trimming (fastq mode only)")
    p.add_argument("--lordec-bin", default="lordec-correct",
                   help="Path to lordec-correct binary")
    p.add_argument("-k", "--kmer", type=int, default=19,
                   help="LoRDEC k-mer size (default: 19)")
    p.add_argument("--solid", type=int, default=3,
                   help="LoRDEC solid k-mer threshold (default: 3)")

    args = p.parse_args()

    with open(args.samples) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            pb, label, illumina = line.rstrip("\n").split("\t")
            process_fastq_mode(pb, label, illumina, args)

    print("\nDone. Output files:", flush=True)
    outdir = Path(args.outdir)
    for f in sorted((outdir / "01_trimmed_RNA_PacBio").glob("*.trimmed.fastq.gz")):
        print(f, flush=True)
    if args.run_lordec:
        for f in sorted((outdir / "02_lordec_corrected_RNA_PacBio").glob("*.lordec.corrected.fasta")):
            print(f, flush=True)


if __name__ == "__main__":
    main()
