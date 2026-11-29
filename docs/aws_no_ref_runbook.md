# AWS runbook: no-ref analysis (manual)

How to run the **no-ref** branch of nc-splice (genome-only HISAT2 index) on one AWS EC2 instance
by hand, archive it in S3, and restore it later. Nothing here provisions resources automatically.
Workflow targets, configuration keys and output paths are described in the
[README](../README.md); the methods are in [`methodology.md`](methodology.md).

Conventions: **[Mac]** runs on your Mac, **[EC2]** in an SSH session on the instance.
`<ANGLE_BRACKETS>` are placeholders. Shell variables (`$BUCKET`, `$IID`, `$VOL`, `$HOST`, `$SG`,
and the argument arrays `P`, `F` in section 3) are set once and must be set again in a new terminal.

## 1. Overview

### Status of the v37 no-ref run (completed)

The run is finished and archived. **Its EC2 instance and data volume no longer exist**; a new run
starts from [section 2](#2-one-time-aws-setup) and restores inputs from S3 ([section 4](#4-archiving-and-restoring)).

| Item | Record |
|---|---|
| Run | 2026-11-07, us-east-2. Pilot on `m6i.2xlarge` (`run_name=pilot1`, ERR188060), full run on `m6i.4xlarge` (17 samples, `run_name=v37`); 40 GB root disk + gp3 data disk at `/data` (150 GB, grown to 300 GB, sufficient) |
| Provenance | repo commit `c24ac61` (branch `dev`); Docker image `sha256:12eb6446…` (`logs/v37/run_info.txt`) |
| Measured | full run 3.5 h (17:34–21:02 UTC); genome-only index 18 min / 6.2 GB (pilot); alignment 4–16 min and ~4.9 GB per sample; TieBrush + TieCov ~42 min per style (`logs/v37/benchmarks/`) |
| Cost | 7.03 h `m6i.2xlarge` + 16.38 h `m6i.4xlarge` = USD 15.28, plus EBS USD 0.87 (account credits) |
| Cleanup | instance terminated 2026-11-07; data volume deleted 2026-11-08 after the S3 archive was checked |
| Not archived (rebuildable) | genome-only HISAT2 index, BLAST databases, default and MANE-filtered merged BAMs, coverage bedgraphs |
| Known gap | `manifests/data_manifest.tsv` covers the pilot data only; the MD5s of all 34 FASTQs are in `config/samples.tsv` and in the S3 object metadata |

Archive (us-east-2, ~USD 3/month):

```
s3://nc-splice/nc-splice/
  raw/geuvadis/fastq/ERR1880xx_{1,2}.fastq.gz   34 FASTQs as published by ENA (MD5 in object metadata)
  refs/gencode_v37/                             GRCh38.p13.genome.fa, gencode.v37.annotation.gtf
  refs/blast/                                   mPanTro3-v2.0.fa (chimp), GRCm39.genome.fa (mouse)
  manifests/                                    data_manifest.tsv, repo_commit.txt, samples.tsv, config.yaml
  runs/pilot1/{results,figures,logs}/
  runs/v37_no_ref/{results,figures,logs}/
  runs/v37_no_ref/bam/                          no_ref_sorted/ (17 BAMs + .bai), edge_matching.merged.bam (Standard-IA)
  images/nc-splice-c24ac61.tar.gz               saved Docker image
```

Results and their comparison with the 2025 report: [`no_ref_results_v37.md`](no_ref_results_v37.md).

## 2. One-time AWS setup

### 2.1 Account prerequisites [Mac]

| Requirement | Check |
|---|---|
| Paid account plan (a Free plan cannot launch m6i) | `aws freetier get-account-plan-state` → `PAID` |
| Region allowed by any Organizations SCP | use that region in every command |
| vCPU quota ≥ 8 (pilot) / ≥ 16 (full run) in the region | `aws service-quotas get-service-quota --service-code ec2 --quota-code L-1216C47A --region <REGION>` |

Enable root MFA, work as an IAM Identity Center user, set a budget alert, and use short-lived
credentials only; never put access keys or `*.pem` files in the repository.

```bash
# [Mac]
brew install awscli
aws configure sso                       # profile name: nc-splice
aws sso login --profile nc-splice       # repeat when the session expires
export AWS_PROFILE=nc-splice AWS_REGION=us-east-2 BUCKET=nc-splice
aws sts get-caller-identity
```

### 2.2 S3 bucket, IAM role, SSH key, security group [Mac]

These cost nothing while idle. Skip any that still exist from the v37 run (`aws s3 ls`,
`aws iam get-role`, `aws ec2 describe-key-pairs`, `aws ec2 describe-security-groups`).

```bash
# [Mac] private bucket (public access is blocked by default), versioned
aws s3 mb "s3://$BUCKET" --region "$AWS_REGION"
aws s3api put-bucket-versioning --bucket "$BUCKET" --versioning-configuration Status=Enabled

# Instance role: read/write this bucket only, no delete (cleanup happens from the Mac)
mkdir -p ~/nc-splice-aws && cd ~/nc-splice-aws          # outside the repository
cat > trust.json <<'EOF'
{ "Version": "2012-10-17",
  "Statement": [{ "Effect": "Allow", "Principal": { "Service": "ec2.amazonaws.com" },
                  "Action": "sts:AssumeRole" }] }
EOF
cat > s3-access.json <<EOF
{ "Version": "2012-10-17",
  "Statement": [
    { "Effect": "Allow", "Action": ["s3:ListBucket"], "Resource": "arn:aws:s3:::$BUCKET" },
    { "Effect": "Allow", "Action": ["s3:GetObject", "s3:PutObject", "s3:AbortMultipartUpload"],
      "Resource": "arn:aws:s3:::$BUCKET/*" } ] }
EOF
aws iam create-role --role-name nc-splice-ec2 --assume-role-policy-document file://trust.json
aws iam put-role-policy --role-name nc-splice-ec2 --policy-name s3-nc-splice \
    --policy-document file://s3-access.json
aws iam create-instance-profile --instance-profile-name nc-splice-ec2
aws iam add-role-to-instance-profile --instance-profile-name nc-splice-ec2 --role-name nc-splice-ec2

# SSH key (stays in ~/.ssh) and SSH from your current IP only
aws ec2 create-key-pair --key-name nc-splice --key-type ed25519 \
    --query KeyMaterial --output text > ~/.ssh/nc-splice.pem && chmod 400 ~/.ssh/nc-splice.pem
export SG=$(aws ec2 create-security-group --group-name nc-splice-ssh \
    --description "SSH from my IP" --query GroupId --output text)
# existing group: export SG=$(aws ec2 describe-security-groups --group-names nc-splice-ssh --query 'SecurityGroups[0].GroupId' --output text)
aws ec2 authorize-security-group-ingress --group-id "$SG" --protocol tcp --port 22 \
    --cidr "$(curl -s https://checkip.amazonaws.com)/32"
```

### 2.3 Launch the instance [Mac]

Ubuntu 24.04 amd64, a 40 GB root disk deleted with the instance, and a separate gp3 data disk that
survives termination (`DeleteOnTermination=false`). Use `m6i.2xlarge` + 150 GB for a pilot, or
launch directly with `m6i.4xlarge` + 300 GB for the full run.

```bash
AMI=$(aws ssm get-parameter \
    --name /aws/service/canonical/ubuntu/server/24.04/stable/current/amd64/hvm/ebs-gp3/ami-id \
    --query Parameter.Value --output text)
export IID=$(aws ec2 run-instances --image-id "$AMI" --instance-type m6i.2xlarge \
    --key-name nc-splice --security-group-ids "$SG" \
    --iam-instance-profile Name=nc-splice-ec2 --metadata-options HttpTokens=required \
    --block-device-mappings '[
      {"DeviceName":"/dev/sda1","Ebs":{"VolumeSize":40,"VolumeType":"gp3","DeleteOnTermination":true}},
      {"DeviceName":"/dev/sdf","Ebs":{"VolumeSize":150,"VolumeType":"gp3","DeleteOnTermination":false}}]' \
    --tag-specifications 'ResourceType=instance,Tags=[{Key=Name,Value=nc-splice},{Key=project,Value=nc-splice}]' \
                         'ResourceType=volume,Tags=[{Key=project,Value=nc-splice}]' \
    --query 'Instances[0].InstanceId' --output text)
aws ec2 wait instance-running --instance-ids "$IID"
export HOST=$(aws ec2 describe-instances --instance-ids "$IID" \
    --query 'Reservations[0].Instances[0].PublicDnsName' --output text)   # changes on every start
export VOL=$(aws ec2 describe-volumes --filters Name=attachment.instance-id,Values="$IID" \
    Name=attachment.device,Values=/dev/sdf --query 'Volumes[0].VolumeId' --output text)
ssh -o ServerAliveInterval=60 -i ~/.ssh/nc-splice.pem ubuntu@"$HOST"
```

### 2.4 Data disk, software, repository, image [EC2]

```bash
# Mount the data disk. Format ONLY a new, empty disk ("data" from file -s): mkfs erases it.
lsblk                                   # the unpartitioned data disk, e.g. nvme1n1
DISK=/dev/<nvme1n1>
sudo file -s "$DISK"
sudo mkfs.ext4 -L ncdata "$DISK"        # new disk only
sudo mkdir -p /data
echo 'LABEL=ncdata /data ext4 defaults,nofail 0 2' | sudo tee -a /etc/fstab
sudo mount -a && sudo chown ubuntu:ubuntu /data && df -h /data

sudo apt-get update && sudo apt-get install -y docker.io docker-buildx git tmux unzip
sudo usermod -aG docker ubuntu          # then exit and ssh in again
curl -fsSL https://awscli.amazonaws.com/awscli-exe-linux-x86_64.zip -o /tmp/awscliv2.zip
unzip -oq /tmp/awscliv2.zip -d /tmp && sudo /tmp/aws/install
aws sts get-caller-identity             # assumed-role/nc-splice-ec2/...: no keys on disk
echo 'export BUCKET=nc-splice' >> ~/.bashrc
```

Run everything long inside `tmux` (`tmux new -s nc`; detach `Ctrl-b d`; `tmux attach -t nc`).

The repository lives on the data disk (with its relative `data/`, `results/`, `figures/`, `logs/`;
`fastq_dir` is `/data/geuvadis/fastq`). Clone it from GitHub if the commit you need is published
there; otherwise copy a git bundle (committed files only; never `scp` the working tree or
`.git`, which can hold untracked files and unreachable objects; keep credentials outside the repository):

```bash
# [EC2] commit published on GitHub
git clone -b dev https://github.com/cindyrenxy/nc-splice.git /data/nc-splice
# or [Mac] -> [EC2] git bundle
git -C ~/Documents/Personal/nc-splice bundle create /tmp/nc-splice.bundle dev
scp -i ~/.ssh/nc-splice.pem /tmp/nc-splice.bundle ubuntu@"$HOST":/data/
git clone -b dev /data/nc-splice.bundle /data/nc-splice                  # [EC2]
# [EC2] pin the commit
cd /data/nc-splice && git checkout <COMMIT> && git log -1 --oneline     # c24ac61 to reproduce v37
```

Build the image (or load the archived one to reproduce v37 exactly, 4.3), check the tools, and
optionally run the tests ([README → Testing](../README.md#testing)):

```bash
# [EC2]
cd /data/nc-splice
docker build -t nc-splice:dev .
docker run --rm -v "$PWD:/work" nc-splice:dev bash shell/check_tools.sh        # every line "ok"

# Shortcut used below (add to ~/.bashrc)
ncs() { docker run --rm -i -v /data/nc-splice:/work -v /data:/data \
            --user "$(id -u):$(id -g)" nc-splice:dev "$@"; }
```

## 3. Running the pipeline [EC2]

Rules that matter for every command:

- Put the target (`download`, `indexes`) **before** `--config`; always pass `--configfile` with `--config`.
- **Always pass `alignment_modes=[no_ref]`.** Without it, `indexes` and the default target also
  build the annotation-guided ref index (~200 GB RAM).
- A pilot must use its own `run_name` (e.g. `pilot1`), never `v37`, so it cannot write production paths.
- `--resources mem_mb` should stay below the instance RAM (30000 on 32 GB, 60000 on 64 GB).
- Add `-n` to any command for a dry run; it should list no `build_index_ref` or `*_ref` job.

### 3.1 Pilot: one sample (ERR188060, the smallest run)

```bash
cd /data/nc-splice
P=(--configfile config/config.yaml --config 'alignment_modes=[no_ref]' 'samples=[60]' run_name=pilot1)
ncs snakemake download "${P[@]}" --cores 4 --resources downloads=4       # FASTQ pair + 4 references, MD5-checked
ncs snakemake indexes  "${P[@]}" --cores 8 --resources mem_mb=30000      # genome-only index + 2 BLAST DBs
ncs snakemake          "${P[@]}" --cores 8 --resources mem_mb=30000 downloads=4 \
    2>&1 | tee logs/pilot1_run_$(date +%Y%m%d_%H%M).log
ncs python3 tests/check_real_run.py --run pilot1 --mode no_ref --other-mode-absent
```

The index (`data/indexes/hisat2_no_ref/hg38.{1..8}.ht2`) and BLAST databases (`data/blast_db/`)
are shared by all runs and reused by the full run. Pass criteria: `check_real_run.py` passes; no
`alignment/ref*` or `junctions/ref` exists; GT-AG has the highest read-weighted frequency; every
figure exists (empty non-canonical/BLAST sets give placeholder figures, expected with one sample).
Per-job runtime and peak memory: `logs/pilot1/benchmarks/*.tsv`.

**Optional reference regression check.** The v37 BLAST databases matched those
behind the 2025 results:

```bash
ncs blastdbcmd -db data/blast_db/chimp_db/chimp_db -info | head -5   # 26 sequences; 3,177,756,316 letters
ncs blastdbcmd -db data/blast_db/mouse_db/mouse_db -info | head -5   # 61 sequences; 2,728,222,451 letters
```

A stricter check re-extracts and re-searches the 38 historical flank queries at commit `eeb2c57`
(`conserved_junctions.fa`, `{chimp,mouse}_blast_results.tsv`): the FASTA must be identical; mouse
differences may come from BLAST 2.12 (historical) vs 2.16 (image).

### 3.2 Full run: 17 samples

Resize first unless launched as `m6i.4xlarge` + 300 GB. A volume cannot shrink and can be modified
once per 6 h. Use `r6i.4xlarge` (128 GB) if TieBrush runs out of memory.

```bash
# [Mac]
aws ec2 stop-instances --instance-ids "$IID" && aws ec2 wait instance-stopped --instance-ids "$IID"
aws ec2 modify-instance-attribute --instance-id "$IID" --instance-type '{"Value":"m6i.4xlarge"}'
aws ec2 modify-volume --volume-id "$VOL" --size 300
aws ec2 start-instances --instance-ids "$IID" && aws ec2 wait instance-running --instance-ids "$IID"
# [EC2] grow the filesystem online (whole-disk ext4)
sudo resize2fs "$(findmnt -no SOURCE /data)" && df -h /data
```

```bash
# [EC2] in tmux
cd /data/nc-splice
F=(--configfile config/config.yaml --config 'alignment_modes=[no_ref]')
ncs snakemake download "${F[@]}" --cores 4 --resources downloads=4 --keep-going   # or restore from S3 (4.3)
ncs snakemake "${F[@]}" --cores 16 --resources mem_mb=60000 downloads=4 -n | sed -n '/^Job stats/,/^total/p'
#   expect align 17, sort_bam 17, extract_junctions 2; no build_index_ref, no *_ref job
ncs snakemake "${F[@]}" --cores 16 --resources mem_mb=60000 downloads=4 \
    2>&1 | tee logs/v37_no_ref_run_$(date +%Y%m%d_%H%M).log
ncs python3 tests/check_real_run.py --run v37 --mode no_ref --other-mode-absent
grep -H "overall alignment rate" logs/v37/align_no_ref_*.log
```

Use only the 17 ERR1880xx accessions in `config/samples.tsv`; the second ENA runs of seven
individuals (ERR2048xx/ERR2049xx) are not part of the analysis.

### 3.3 Resume after an interruption

Snakemake skips jobs whose outputs are complete. Jobs inside tmux survive an SSH drop; after an
instance stop, start it and resume. Finished BAMs stay on the data disk.

```bash
ncs snakemake "${F[@]}" --cores 16 --resources mem_mb=60000 downloads=4 --unlock   # only after a killed run
ncs snakemake "${F[@]}" --cores 16 --resources mem_mb=60000 downloads=4 --rerun-incomplete
```

Do not use `--forcerun` / `-F` on alignment or junction rules: they re-align samples.

## 4. Archiving and restoring

### 4.1 Inputs [EC2]

Upload inputs once, with the MD5 attached as object metadata, then record what was stored.

```bash
cd /data/geuvadis/fastq
awk -F'\t' 'NR>1 {n=split($7,a,"/"); print $8"  "a[n]; n=split($10,b,"/"); print $11"  "b[n]}' \
    /data/nc-splice/config/samples.tsv > MD5SUMS.expected
md5sum -c MD5SUMS.expected                                             # 34 x OK (full run)
for f in *.fastq.gz; do
    aws s3 cp "$f" "s3://$BUCKET/nc-splice/raw/geuvadis/fastq/$f" --metadata md5="$(md5sum "$f" | cut -d' ' -f1)"
done
cd /data/nc-splice/data/refs
for f in GRCh38.p13.genome.fa gencode.v37.annotation.gtf; do
    aws s3 cp "$f" "s3://$BUCKET/nc-splice/refs/gencode_v37/$f" --metadata md5="$(md5sum "$f" | cut -d' ' -f1)"
done
for f in mPanTro3-v2.0.fa GRCm39.genome.fa; do
    aws s3 cp "$f" "s3://$BUCKET/nc-splice/refs/blast/$f" --metadata md5="$(md5sum "$f" | cut -d' ' -f1)"
done
cd /data
{ printf "file\tbytes\tmd5\n"
  for f in geuvadis/fastq/*.fastq.gz nc-splice/data/refs/*; do
      printf "%s\t%s\t%s\n" "$f" "$(stat -c %s "$f")" "$(md5sum "$f" | cut -d' ' -f1)"
  done; } > data_manifest.tsv
git -C nc-splice rev-parse HEAD > repo_commit.txt
for f in data_manifest.tsv repo_commit.txt nc-splice/config/samples.tsv nc-splice/config/config.yaml; do
    aws s3 cp "$f" "s3://$BUCKET/nc-splice/manifests/$(basename "$f")"
done
```

### 4.2 Outputs and software [EC2]

`RUN` is the `run_name` and `DEST` the S3 run folder (`pilot1` → `runs/pilot1`, `v37` →
`runs/v37_no_ref`).

```bash
cd /data/nc-splice
RUN=v37 DEST=runs/v37_no_ref
{ git rev-parse HEAD; docker image inspect nc-splice:dev --format '{{.Id}}'
  curl -s -H "X-aws-ec2-metadata-token: $(curl -s -X PUT http://169.254.169.254/latest/api/token \
      -H 'X-aws-ec2-metadata-token-ttl-seconds: 60')" http://169.254.169.254/latest/meta-data/instance-type
} > "logs/$RUN/run_info.txt"
aws s3 sync "results/$RUN" "s3://$BUCKET/nc-splice/$DEST/results/" \
    --exclude "*.bam" --exclude "*.bai" --exclude "*coverage.bedgraph"
aws s3 sync "figures/$RUN" "s3://$BUCKET/nc-splice/$DEST/figures/"
aws s3 sync "logs/$RUN"    "s3://$BUCKET/nc-splice/$DEST/logs/"
aws s3 cp logs/ "s3://$BUCKET/nc-splice/$DEST/logs/" --recursive --exclude "*" --include "${RUN}_*run_*.log"
# Full run: the annotation-independent merged BAM and the per-sample BAMs (Standard-IA)
aws s3 cp "results/$RUN/junctions/no_ref/edge_matching/merged.bam" \
    "s3://$BUCKET/nc-splice/$DEST/bam/edge_matching.merged.bam" --storage-class STANDARD_IA
aws s3 sync "results/$RUN/alignment/no_ref_sorted" "s3://$BUCKET/nc-splice/$DEST/bam/no_ref_sorted/" \
    --storage-class STANDARD_IA
# The exact software (~1.6 GB), once per commit
docker save nc-splice:dev | gzip > /data/nc-splice-image.tar.gz
aws s3 cp /data/nc-splice-image.tar.gz "s3://$BUCKET/nc-splice/images/nc-splice-$(git rev-parse --short HEAD).tar.gz"
aws s3 ls "s3://$BUCKET/nc-splice/$DEST/" --recursive --summarize --human-readable | tail -2
```

Copy tables, figures and logs (not BAMs; S3 egress ~USD 0.09/GB) into the repository on your Mac,
where `results/`, `figures/` and `logs/` are gitignored:

```bash
# [Mac] repository root
aws s3 sync "s3://$BUCKET/nc-splice/runs/v37_no_ref/" ./v37_download/ --exclude "bam/*"
mkdir -p results figures logs
mv v37_download/results results/v37 && mv v37_download/figures figures/v37 \
    && mv v37_download/logs logs/v37 && rmdir v37_download
```

### 4.3 Restore on a new instance [EC2]

After sections 2.2–2.4 (a new data disk, the repository at the archived commit):

```bash
cd /data/nc-splice
# Same software as v37 (otherwise docker build); the loaded image is tagged nc-splice:dev
aws s3 cp "s3://$BUCKET/nc-splice/images/nc-splice-c24ac61.tar.gz" /data/
docker load < /data/nc-splice-c24ac61.tar.gz
# Inputs
aws s3 sync "s3://$BUCKET/nc-splice/raw/geuvadis/fastq/" /data/geuvadis/fastq/
aws s3 cp "s3://$BUCKET/nc-splice/refs/gencode_v37/" data/refs/ --recursive
aws s3 cp "s3://$BUCKET/nc-splice/refs/blast/"       data/refs/ --recursive
```

The workflow re-checks every FASTQ MD5 (`verify_fastq_md5`) before aligning. The index and BLAST
databases are rebuilt by `snakemake indexes` (3.1). The archived sorted BAMs
(`runs/v37_no_ref/bam/no_ref_sorted/`) can be synced back to `results/v37/alignment/no_ref_sorted/`
for per-sample QC; reusing them to skip alignment is untested (the freshly written FASTQ MD5
markers and index are newer than the BAMs, so Snakemake may schedule re-alignment). Check with
`-n` before running.

## 5. Cleanup [Mac]

Stop the instance whenever it is idle; a stopped instance still pays for both EBS volumes.

```bash
aws ec2 stop-instances --instance-ids "$IID" && aws ec2 wait instance-stopped --instance-ids "$IID"
aws ec2 start-instances --instance-ids "$IID"                  # later; then fetch the new $HOST (2.3)
```

When the work is finished, first confirm the archive is complete (`aws s3 ls ... --summarize`
from 4.2), then terminate. The root disk is deleted with the instance; **the data disk survives
and is billed until deleted. Deleting it is irreversible.**

```bash
aws ec2 terminate-instances --instance-ids "$IID" && aws ec2 wait instance-terminated --instance-ids "$IID"
aws ec2 delete-volume --volume-id "$VOL"
# Nothing billable left in the region:
aws ec2 describe-instances --filters Name=tag:project,Values=nc-splice \
    --query 'Reservations[].Instances[].[InstanceId,State.Name]' --output text
aws ec2 describe-volumes --filters Name=tag:project,Values=nc-splice --query 'Volumes[].[VolumeId,State,Size]' --output text
aws ec2 describe-snapshots --owner-ids self --query 'Snapshots[].[SnapshotId,VolumeSize]' --output text
aws ec2 describe-addresses --query 'Addresses[].PublicIp' --output text
```

The S3 archive costs ~USD 3/month. FASTQs can be removed later (ENA keeps them; MD5s are pinned in
`config/samples.tsv`); with versioning on, deleted objects bill until their versions are removed.

## 6. Troubleshooting

| Symptom | Fix |
|---|---|
| `explicit deny in a service control policy` | Region not allowed by the Organization; use the allowed region everywhere (2.1) |
| m6i rejected on a new account / `VcpuLimitExceeded` | Paid plan; vCPU quota `L-1216C47A` in that region (2.1) |
| `ssh` times out | Your IP changed: add it to the security group (2.2) |
| `Broken pipe` on an idle SSH session | Reconnect with `-o ServerAliveInterval=60`, then `tmux attach -t nc` |
| New DNS name after `start-instances` | Expected; rerun the `describe-instances` line (2.3) |
| `download_fastq`: `curl exit 56` or `md5 MISMATCH` | ENA dropped the connection; rerun `download` with `--keep-going`; verified files are skipped |
| `Directory cannot be locked` / incomplete outputs | `--unlock`, then `--rerun-incomplete` (3.3) |
| Deleted S3 object still billed | `aws s3api list-object-versions` and `aws s3api delete-object --bucket "$BUCKET" --key <key> --version-id <id>` |
