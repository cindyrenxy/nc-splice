# AWS runbook: no-ref analysis (manual)

A step-by-step guide for running the **no-ref** branch of nc-splice (genome-only HISAT2 index) on
AWS EC2 by hand. Every command is typed by you; nothing here provisions resources automatically.

Conventions:

- **[Mac]** runs in a terminal on your Mac; **[EC2]** runs in an SSH session on the instance.
- `<ANGLE_BRACKETS>` are placeholders you replace. Shell variables set once (`$BUCKET`, `$IID`, ...)
  are reused below; re-`export` them in a new terminal.
- **[repo]** marks commands that only use what the repository already supported before the
  no-ref work; **[new]** marks commands that depend on `alignment_modes` / single-mode analysis
  (added 2026-11-04) or on `tests/check_real_run.py`.
- Prices are approximate us-east-1 on-demand prices; check the AWS pricing pages for your region.
  The m6i prices were the same in us-east-2, where the v37 run was billed USD 0.384/h and 0.768/h.
  Times and sizes marked *estimate* have not been measured; the pilot measures them.

Scientific scope is unchanged: 17 Geuvadis runs (ERR1880xx), 100 reads summed over the XS
records of a structural junction in the TieBrush-merged BED of all samples (not per sample),
±50 bp flanks, BLASTN E <= 1e-5, GENCODE v37 / GRCh38.p13 "ALL" genome. A one-sample pilot checks
function and resources; its junction counts are not scientific results.

## Status of the v37 no-ref run (completed)

| Item | Record |
|---|---|
| Run | 2026-11-07, us-east-2, `m6i.2xlarge` pilot (`pilot1`, ERR188060) then `m6i.4xlarge` full run (17 samples), repo commit `c24ac61`, image `sha256:12eb6446…` (`logs/v37/run_info.txt`) |
| Measured | full run 3.5 h (17:34–21:02 UTC); genome-only index 18 min / 6.2 GB on the pilot; per-sample alignment 4–16 min, ~4.9 GB; TieBrush+TieCov ~42 min per style (`logs/v37/benchmarks/`) |
| Compute cost | 7.03 h `m6i.2xlarge` + 16.38 h `m6i.4xlarge` = USD 15.28, plus EBS USD 0.87 (covered by account credits) |
| Cleanup | instance terminated 2026-11-07; 300 GB data volume deleted 2026-11-08 after checking the S3 archive; nothing else is running |
| Archive (`s3://nc-splice/nc-splice/`) | `raw/geuvadis/fastq/` (34 FASTQs; sizes match `config/samples.tsv`, MD5 in object metadata), `refs/`, `runs/pilot1/`, `runs/v37_no_ref/{results,figures,logs}`, `runs/v37_no_ref/bam/` (17 sorted BAMs + `.bai`, edge-matching merged BAM; Standard-IA), `images/nc-splice-c24ac61.tar.gz`; ~USD 3/month |
| Not archived (rebuildable) | genome-only HISAT2 index, BLAST databases, default and MANE-filtered merged BAMs, coverage bedgraphs |
| Known gap | `manifests/data_manifest.tsv` was written during the pilot only (A.4 was not repeated after A.5); the MD5s of all 34 FASTQs are in `config/samples.tsv` and in the S3 object metadata |

The results and their comparison with the 2025 report are in
[`docs/no_ref_results_v37.md`](no_ref_results_v37.md).

## Order of work

**One-time infrastructure** (done once per account and instance):

1. **Phase 0** [Mac]: account limits and safety, AWS CLI sign-in, S3 bucket, IAM role, SSH key.
2. **Phase B, steps B.1–B.6**: launch the instance, mount EBS, connect, install, clone, build Docker.

**Repeatable workflow execution** (per dataset or run; the instance and disk are reused):

3. **Phase A** [EC2]: download the pilot sample and references, verify MD5, copy them to S3.
4. **Phase B, steps B.7–B.13**: tests, index, one-sample pilot, inspection, archive, stop.
5. **Phase C**: resize, all 17 runs, full no-ref analysis, archive, clean up.

[Troubleshooting](#troubleshooting) and the [cost overview](#cost-overview-approximate-us-east-1-on-demand)
are at the end.

Data transfer runs on EC2 because S3 cannot fetch a URL by itself: something must download the
file and upload it. Downloading to your Mac and uploading again would move ~68 GB twice over a
home connection. Traffic from the internet into EC2, and between EC2 and S3 in the same region,
costs nothing.

## Concepts (short)

| Term | What it is here |
|---|---|
| **EC2** | A virtual machine billed per second while *running*. A stopped instance costs nothing for compute. |
| **EBS** | A network disk attached to one instance; billed per GB-month whether the instance runs or not. Holds the repo, references, FASTQs and results while you work. |
| **S3** | Object storage (a "bucket" of files). Durable and cheaper than EBS; it is not a disk. Use `aws s3 cp` / `aws s3 sync` to copy files in and out. |
| **IAM role / instance profile** | Permissions attached to the instance. Programs on the instance get short-lived credentials automatically, so no access key is ever stored on disk or in the repo. |
| **Security group** | The instance firewall. Here: SSH (port 22) from your IP only. |
| **Key pair** | The SSH key for logging in. The private key stays in `~/.ssh` on your Mac, never in the repo. |
| **Region** | Where everything lives. Use one region for the bucket, instance and volumes (cross-region transfer is billed). |

---

## Phase 0 — one-time setup [Mac]

### 0.0 Account limits that block launching

Check these before anything else; each one stops the launch with an error that does not name
the cause clearly.

| Limit | Check | Requirement |
|---|---|---|
| Account plan | `aws freetier get-account-plan-state` | `PAID`. A Free plan account can launch only small Free Tier instance types (no m6i). Upgrading keeps the remaining credits. |
| Allowed region | an `explicit deny ... service control policy` error | If the account belongs to an AWS Organization, an SCP may allow only some regions. Use an allowed region for every command (`--region`), even if the CLI default region differs. |
| vCPU quota | `aws service-quotas get-service-quota --service-code ec2 --quota-code L-1216C47A --region <REGION>` | At least 8 for the pilot (m6i.2xlarge) and 16 for the full run (m6i.4xlarge). The quota is per region. |

### 0.1 Account safety and a budget

1. Sign in to the AWS console as root once: enable **MFA** on the root user. Do not create root
   access keys.
2. Create a daily-use administrator in **IAM Identity Center** (console → IAM Identity Center →
   enable → Users → add user → assign the account with the `AdministratorAccess` permission set).
   Note the **AWS access portal URL** it shows.
3. Billing → **Budgets** → create a monthly cost budget (e.g. USD 50) with an e-mail alert at 80 %.
   Budgets alert you; they do not stop resources.

### 0.2 AWS CLI with short-lived credentials

```bash
# [Mac] install AWS CLI v2 (either line)
brew install awscli
# curl -o AWSCLIV2.pkg https://awscli.amazonaws.com/AWSCLIV2.pkg && sudo installer -pkg AWSCLIV2.pkg -target /

aws --version                      # aws-cli/2.x

# Sign in through IAM Identity Center. Answers: start URL = access portal URL from 0.1,
# region = <REGION>, profile name = nc-splice
aws configure sso
aws sso login --profile nc-splice  # repeat when the session expires (hours)

export AWS_PROFILE=nc-splice
export AWS_REGION=us-east-2        # region of the v37 run; use the same region everywhere
                                   # (~/.aws/config may default to another region)
aws sts get-caller-identity        # prints your account and assumed role
```

Recent AWS CLI v2 versions also offer `aws login` (console sign-in, short-lived credentials) as an
alternative to IAM Identity Center. `aws configure list` should show a credential type such as `sso` or
`login`, never static keys.

`aws configure sso` caches temporary credentials under `~/.aws/`, outside the repository. Do not run
`aws configure` with access keys, and never put credentials in the repo. `.gitignore` excludes
`aws_secrets/`, `.aws/`, `*.pem`, `*.key`, `credentials*` and `.env*` as a safety net.

### 0.3 Private S3 bucket

```bash
# [Mac] the v37 run used the bucket "nc-splice" in us-east-2 (bucket names are global;
# pick another unique name in a different account)
export BUCKET=nc-splice

aws s3 mb "s3://$BUCKET" --region "$AWS_REGION"          # skip if the bucket already exists
# New buckets block public access and encrypt objects (SSE-S3) by default; confirm:
aws s3api get-public-access-block --bucket "$BUCKET"     # all four settings true
aws s3api put-bucket-versioning --bucket "$BUCKET" --versioning-configuration Status=Enabled
aws s3api put-bucket-tagging --bucket "$BUCKET" --tagging 'TagSet=[{Key=project,Value=nc-splice}]'
```

Versioning keeps overwritten or deleted objects, which protects against mistakes. Old versions are
billed too.

Layout used below:

```
s3://$BUCKET/nc-splice/
  raw/geuvadis/fastq/ERR1880xx_{1,2}.fastq.gz   FASTQs exactly as published by ENA
  refs/gencode_v37/                             GRCh38.p13.genome.fa, gencode.v37.annotation.gtf
  refs/blast/                                   mPanTro3-v2.0.fa (chimp), GRCm39.genome.fa (mouse)
  manifests/                                    data_manifest.tsv, samples.tsv, config.yaml, commit
  runs/<run_name>/{results,figures,logs}/       archived outputs
  images/                                       saved Docker image
```

### 0.4 IAM role for the instance (S3 access without keys)

```bash
# [Mac] policy files go in a scratch directory outside the repository
mkdir -p ~/nc-splice-aws && cd ~/nc-splice-aws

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
```

The role can read and write this one bucket only. It cannot delete objects, so cleanup happens
from your Mac.

### 0.5 SSH key pair and firewall

```bash
# [Mac] the private key goes to ~/.ssh (never into the repository)
aws ec2 create-key-pair --key-name nc-splice --key-type ed25519 \
    --query KeyMaterial --output text > ~/.ssh/nc-splice.pem
chmod 400 ~/.ssh/nc-splice.pem

export SG=$(aws ec2 create-security-group --group-name nc-splice-ssh \
    --description "SSH from my IP" --query GroupId --output text)
aws ec2 authorize-security-group-ingress --group-id "$SG" --protocol tcp --port 22 \
    --cidr "$(curl -s https://checkip.amazonaws.com)/32"
# If your IP changes later, add the new one the same way (and revoke the old rule).
```

---

## Phase B (part 1) — launch and prepare the instance (one-time)

### B.1 Launch an amd64 instance [Mac]

The pilot uses **m6i.2xlarge** (8 vCPU, 32 GB RAM, ~USD 0.38/h). The genome-only HISAT2 index
needs ~8 GB RAM (HISAT2 manual; the config reserves 16 GB) and an alignment process ~5–8 GB
(*estimate*). Two disks: a 40 GB root disk (OS, Docker), deleted with the instance, and a 150 GB
gp3 **data** disk (~USD 12/month), kept when the instance is terminated.

```bash
# [Mac] current Ubuntu 24.04 LTS amd64 image published by Canonical
AMI=$(aws ssm get-parameter \
    --name /aws/service/canonical/ubuntu/server/24.04/stable/current/amd64/hvm/ebs-gp3/ami-id \
    --query Parameter.Value --output text)

export IID=$(aws ec2 run-instances --image-id "$AMI" --instance-type m6i.2xlarge \
    --key-name nc-splice --security-group-ids "$SG" \
    --iam-instance-profile Name=nc-splice-ec2 \
    --metadata-options HttpTokens=required \
    --block-device-mappings '[
      {"DeviceName":"/dev/sda1","Ebs":{"VolumeSize":40,"VolumeType":"gp3","DeleteOnTermination":true}},
      {"DeviceName":"/dev/sdf","Ebs":{"VolumeSize":150,"VolumeType":"gp3","DeleteOnTermination":false}}]' \
    --tag-specifications 'ResourceType=instance,Tags=[{Key=Name,Value=nc-splice},{Key=project,Value=nc-splice}]' \
                         'ResourceType=volume,Tags=[{Key=project,Value=nc-splice}]' \
    --query 'Instances[0].InstanceId' --output text)
echo "$IID"

aws ec2 wait instance-running --instance-ids "$IID"
export HOST=$(aws ec2 describe-instances --instance-ids "$IID" \
    --query 'Reservations[0].Instances[0].PublicDnsName' --output text)
# ID of the data volume (needed to resize or delete it later)
export VOL=$(aws ec2 describe-volumes --filters Name=attachment.instance-id,Values="$IID" \
    Name=attachment.device,Values=/dev/sdf --query 'Volumes[0].VolumeId' --output text)
echo "$HOST $VOL"
```

Billing starts now: compute (~USD 0.38/h), both volumes, and the public IPv4 address
(~USD 0.005/h).

### B.2 Connect from your Mac [Mac]

```bash
ssh -i ~/.ssh/nc-splice.pem ubuntu@"$HOST"
```

The public DNS name changes every time the instance is stopped and started; run the
`describe-instances` line from B.1 again to get the new one.

### B.3 Mount the data volume [EC2]

```bash
lsblk                                  # the 150G disk without partitions, e.g. nvme1n1
DISK=/dev/<nvme1n1>
sudo file -s "$DISK"                   # "data" = empty. Format ONLY an empty disk:
sudo mkfs.ext4 -L ncdata "$DISK"       # first time only; this erases the disk
sudo mkdir -p /data
echo 'LABEL=ncdata /data ext4 defaults,nofail 0 2' | sudo tee -a /etc/fstab
sudo mount -a && df -h /data
sudo chown ubuntu:ubuntu /data
```

### B.4 Install Docker, Git and AWS CLI [EC2]

```bash
sudo apt-get update
sudo apt-get install -y docker.io docker-buildx git tmux unzip
sudo usermod -aG docker ubuntu         # then log out (exit) and ssh in again
curl -fsSL https://awscli.amazonaws.com/awscli-exe-linux-x86_64.zip -o /tmp/awscliv2.zip
unzip -oq /tmp/awscliv2.zip -d /tmp && sudo /tmp/aws/install   # -o: no prompts if rerun

docker buildx version                  # BuildKit is required (Dockerfile uses TARGETARCH); if this
                                       # fails, install Docker Engine per docs.docker.com/engine/install/ubuntu
aws sts get-caller-identity            # shows assumed-role/nc-splice-ec2/<instance id>: no keys on disk
export BUCKET=nc-splice               # add these exports to ~/.bashrc
```

Use `tmux` for anything long: `tmux new -s nc` starts a session, `Ctrl-b d` detaches, and
`tmux attach -t nc` reattaches after reconnecting. Jobs keep running when SSH drops.

### B.5 Get the repository at the intended commit

The `dev` branch is only on your Mac (not pushed). Pick one option:

```bash
# Option 1 [Mac -> EC2], no push: a git bundle contains only committed files, so the
# untracked aws_secrets/ directory can never be copied (never scp/rsync the working tree).
git -C ~/Documents/Personal/nc-splice bundle create /tmp/nc-splice.bundle dev
git -C ~/Documents/Personal/nc-splice rev-parse dev          # note the commit hash
scp -i ~/.ssh/nc-splice.pem /tmp/nc-splice.bundle ubuntu@"$HOST":/data/
# [EC2]
git clone -b dev /data/nc-splice.bundle /data/nc-splice

# Option 2 [EC2], after you push dev to your GitHub remote yourself:
# git clone -b dev https://github.com/cindyrenxy/nc-splice.git /data/nc-splice

# [EC2] pin the exact commit
cd /data/nc-splice && git checkout <COMMIT_HASH> && git log -1 --oneline
```

The repo lives on the data disk, so `data/refs`, `data/indexes`, `data/blast_db`, `results/`,
`figures/` and `logs/` (all relative paths) live on EBS too. `fastq_dir` is `/data/geuvadis/fastq`.

### B.6 Build and validate the Docker image [EC2] [repo]

```bash
cd /data/nc-splice
docker build -t nc-splice:dev .                     # native amd64; ~10–20 min (estimate)
docker run --rm -v "$PWD:/work" nc-splice:dev bash shell/check_tools.sh   # every line "ok"

# Shortcut used below: run a command in the image with the repo and /data mounted.
ncs() { docker run --rm -i -v /data/nc-splice:/work -v /data:/data \
            --user "$(id -u):$(id -g)" nc-splice:dev "$@"; }
# (add the function to ~/.bashrc)
```

---

## Phase A — public data to S3 [EC2] (repeatable)

The repository already records the sources: `config/samples.tsv` (ENA run accession, per-mate
URL, MD5, bytes) and `config/config.yaml` (GENCODE / NCBI URLs and MD5 of the `.gz` files). The
workflow's `download` target fetches them with `shell/fetch_verified.sh`: it resumes partial
files, checks the MD5 before a file appears under its final name, and decompresses references
after the check.

### A.1 One sample (ERR188060) and all references [repo]

ERR188060 is the smallest run (15.2 M read pairs; 1.07 + 1.08 GB).

```bash
# [EC2] in tmux
cd /data/nc-splice
ncs snakemake download --configfile config/config.yaml \
    --config 'samples=[60]' run_name=pilot1 --cores 4 --resources downloads=4
```

The positional target (`download`) must come **before** `--config`, because `--config` consumes
every following `key=value` word. This downloads ~2.2 GB of FASTQ plus four references:
GRCh38.p13 (~3.1 GB unpacked), the v37 GTF, chimp GCF_028858775.2 and mouse GRCm39. It writes
MD5 markers to `results/pilot1/qc/fastq_md5/*.ok` and logs to `logs/pilot1/download_*.log`.

### A.2 Verify checksums against the manifest [repo]

```bash
# [EC2] expected MD5s straight from config/samples.tsv (columns 7/8 and 10/11)
awk -F'\t' 'NR>1 {n=split($7,a,"/"); print $8"  "a[n]; n=split($10,b,"/"); print $11"  "b[n]}' \
    config/samples.tsv > /data/geuvadis/fastq/MD5SUMS.expected
cd /data/geuvadis/fastq && grep ERR188060 MD5SUMS.expected | md5sum -c -   # both "OK"
cd /data/nc-splice && grep -h "md5 OK" logs/pilot1/download_*.log           # references
```

### A.3 Upload to S3, with the MD5 attached to each object

```bash
# [EC2] FASTQs as published by ENA
for f in /data/geuvadis/fastq/ERR188060_{1,2}.fastq.gz; do
    aws s3 cp "$f" "s3://$BUCKET/nc-splice/raw/geuvadis/fastq/$(basename "$f")" \
        --metadata md5="$(md5sum "$f" | cut -d' ' -f1)"
done
# References (decompressed, as used by the workflow)
cd /data/nc-splice/data/refs
for f in GRCh38.p13.genome.fa gencode.v37.annotation.gtf; do
    aws s3 cp "$f" "s3://$BUCKET/nc-splice/refs/gencode_v37/$f" --metadata md5="$(md5sum "$f" | cut -d' ' -f1)"
done
for f in mPanTro3-v2.0.fa GRCm39.genome.fa; do
    aws s3 cp "$f" "s3://$BUCKET/nc-splice/refs/blast/$f" --metadata md5="$(md5sum "$f" | cut -d' ' -f1)"
done
aws s3 ls "s3://$BUCKET/nc-splice/" --recursive --human-readable --summarize
aws s3api head-object --bucket "$BUCKET" \
    --key nc-splice/raw/geuvadis/fastq/ERR188060_1.fastq.gz --query Metadata   # == samples.tsv MD5
```

The MANE inputs are the v37 GTF itself: `prepare_mane` and `mane_analysis` derive the MANE
Select tables from it in every run (`results/<run>/mane/`), and those tables are archived with
the run results.

Alternative without local disk, for reference: `curl -fsSL "$URL" | tee >(md5sum > f.md5) | aws s3
cp - s3://.../f`. It streams straight into S3 but cannot resume and checks the MD5 only after the
upload. Staging on EBS (above) is simpler, and the pipeline needs the files on EBS anyway.

### A.4 Data manifest

```bash
# [EC2] what is in S3, with sizes and MD5s, next to the sources it came from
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

`samples.tsv` and `config.yaml` hold the source URLs and upstream MD5s; `data_manifest.tsv` holds
what was actually stored. Regenerate and upload the manifest whenever you add data (A.5).

### A.5 All 17 runs (after the pilot passes) [repo]

Do this at the start of Phase C, after resizing the data disk (C.1). It adds ~68 GB of FASTQ.

```bash
# [EC2] in tmux
cd /data/nc-splice
ncs snakemake download --configfile config/config.yaml --cores 4 --resources downloads=4 --keep-going
#   ENA connections drop at times (curl exit 56): rerun the same command until it reports 100% done;
#   finished files are skipped
cd /data/geuvadis/fastq && md5sum -c MD5SUMS.expected                     # 34 x OK
for f in /data/geuvadis/fastq/*.fastq.gz; do
    aws s3 cp "$f" "s3://$BUCKET/nc-splice/raw/geuvadis/fastq/$(basename "$f")" \
        --metadata md5="$(md5sum "$f" | cut -d' ' -f1)"
done
# then redo A.4
```

Use only the 17 ERR1880xx accessions in `config/samples.tsv`. Seven of these individuals have a
second ENA run (ERR2048xx/ERR2049xx); the historical analysis did not use them, and neither
should this one.

---

## Phase B (part 2) — one-sample pilot (repeatable)

### B.7 Tests on amd64 [EC2] [repo + new]

Run these before spending hours on the index:

```bash
cd /data/nc-splice
docker run --rm -v "$PWD:/work" nc-splice:dev python -m unittest discover -s tests/unit
docker run --rm -v "$PWD:/work" nc-splice:dev bash tests/run_synthetic_test.sh
# Expect "SUMMARY: N passed, 0 failed". Step 11 is the no-ref-only run [new].
```

### B.8 Data from S3 (practice restoring) [EC2]

On the same data disk the files from Phase A are already in place. To practise a restore (as on a
fresh disk) and check that the S3 copies are intact:

```bash
mkdir -p /data/restore_test
aws s3 cp "s3://$BUCKET/nc-splice/raw/geuvadis/fastq/ERR188060_1.fastq.gz" /data/restore_test/
cd /data/restore_test && grep ERR188060_1 /data/geuvadis/fastq/MD5SUMS.expected | md5sum -c -
rm -r /data/restore_test
# Fresh disk: aws s3 sync s3://$BUCKET/nc-splice/raw/geuvadis/fastq/ /data/geuvadis/fastq/
#             aws s3 cp  s3://$BUCKET/nc-splice/refs/gencode_v37/ data/refs/ --recursive  (same for refs/blast/)
# The workflow then re-checks every FASTQ MD5 (verify_fastq_md5) before aligning.
```

### B.9 Genome-only HISAT2 index and BLAST databases [EC2] [new]

```bash
cd /data/nc-splice   # in tmux
ncs snakemake indexes --configfile config/config.yaml \
    --config 'alignment_modes=[no_ref]' run_name=pilot1 \
    --cores 8 --resources mem_mb=30000 -n          # dry run: build_index_no_ref + 2 build_blast_db, NO build_index_ref
ncs snakemake indexes --configfile config/config.yaml \
    --config 'alignment_modes=[no_ref]' run_name=pilot1 \
    --cores 8 --resources mem_mb=30000
```

**Without `alignment_modes=[no_ref]`, the `indexes` target would also build the ref index
(~200 GB RAM).** Expected results: `data/indexes/hisat2_no_ref/hg38.{1..8}.ht2` (`.ht2`, not `.ht2l`;
~4–5 GB, *estimate*), shared by all runs; `data/blast_db/{chimp,mouse}_db/`; benchmarks in
`logs/pilot1/benchmarks/hisat2_index_no_ref.tsv`. Time: ~1–2 h on 8 threads (*estimate*).

Optional regression check of the genome and BLAST databases against the retained historical
results (38 ref-mode flank queries, commit `eeb2c57`):

```bash
mkdir -p results/pilot1/regression && cd results/pilot1/regression
git show eeb2c57:conserved_junctions.fa > hist.fa
grep '^>' hist.fa | sed 's/^>//' | awk -F'::|:|-' -v OFS='\t' '{print $2, $3, $4, $1}' > hist.bed
cd /data/nc-splice
ncs bedtools getfasta -fi data/refs/GRCh38.p13.genome.fa -bed results/pilot1/regression/hist.bed \
    -name -fo results/pilot1/regression/new.fa
diff results/pilot1/regression/hist.fa results/pilot1/regression/new.fa && echo "genome: identical flanks"
ncs blastdbcmd -db data/blast_db/chimp_db/chimp_db -info | head -5   # historical: 26 sequences; 3,177,756,316 letters
ncs blastdbcmd -db data/blast_db/mouse_db/mouse_db -info | head -5   # historical: 61 sequences; 2,728,222,451 letters
for sp in chimp mouse; do
    ncs blastn -query results/pilot1/regression/hist.fa -db data/blast_db/${sp}_db/${sp}_db \
        -evalue 1e-5 -outfmt 6 -max_target_seqs 1 -out results/pilot1/regression/${sp}.tsv
    diff <(git show eeb2c57:${sp}_blast_results.tsv | tail -n +2 | cut -f1,2,11) \
         <(cut -f1,2,11 results/pilot1/regression/${sp}.tsv) && echo "$sp: same hits and E-values"
done
```

A FASTA difference means the genome is not the historical one: stop and investigate. A different
chimp database size is the open item S.3. The historical mouse search used BLAST 2.12 (the image
has 2.16), so record mouse differences rather than treating them as failures.

### B.10 One-sample no-ref pilot through the whole downstream workflow [EC2] [new]

```bash
cd /data/nc-splice   # in tmux
PILOT=(snakemake --configfile config/config.yaml
       --config 'alignment_modes=[no_ref]' 'samples=[60]' run_name=pilot1
       --cores 8 --resources mem_mb=30000 downloads=4)
ncs "${PILOT[@]}" -n | sed -n '/^Job stats/,/^total/p'
#   expect: align 1, sort_bam 1, extract_junctions 2, sample_analysis_no_ref_{default,edge_matching},
#   mane_validated_no_ref, strand_audit, flank_junctions, conservation_blast, plot_conservation_no_ref ...
#   and no build_index_ref and no *_ref job
ncs "${PILOT[@]}" 2>&1 | tee logs/pilot1_run_$(date +%Y%m%d_%H%M).log
```

`samples=[60]` and `run_name=pilot1` only affect this command; `config/config.yaml` is unchanged.
Do not use a `run_name` such as `v37`: the pilot must not write production paths. Snakemake caps a
job's `mem_mb` at `--resources mem_mb`, so 30000 suits a 32 GB instance.

### B.11 Inspect logs, resources and outputs [EC2]

```bash
cd /data/nc-splice
grep "overall alignment rate" logs/pilot1/align_no_ref_60.log
# Runtime, peak memory and CPU time of every job:
for f in logs/pilot1/benchmarks/*.tsv; do
    awk -v n="$(basename "$f" .tsv)" 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
        {printf "%-40s %9.0f s  max_rss %8.0f MB  cpu %9.0f s\n", n, $h["s"], $h["max_rss"], $h["cpu_time"]}' "$f"
done
du -sh /data/geuvadis/fastq data/refs data/indexes data/blast_db \
       results/pilot1/alignment/no_ref_sorted results/pilot1/junctions/no_ref/*
df -h / /data
ls results/pilot1/alignment results/pilot1/junctions        # no ref*, no hisat2_index_ref
column -t results/pilot1/junctions/no_ref/strand_audit.tsv | less -S
ncs python3 tests/check_real_run.py --run pilot1 --mode no_ref --other-mode-absent   # [new]
ls figures/pilot1/                                           # *_no_ref.png + GENCODE_PILOT1.png
```

While a job runs, `htop` (CPU and memory) and `watch df -h /data` (disk) show live usage; the
benchmark `max_rss` is the peak per job.

Pass criteria:

| Check | Pass |
|---|---|
| No ref | dry run without `build_index_ref`/`*_ref` jobs; no `alignment/ref*`, `junctions/ref`, `hisat2_index_ref`; `check_real_run.py --other-mode-absent` passes |
| Inputs | `results/pilot1/qc/fastq_md5/ERR188060_{1,2}.ok` exist; reference logs say `md5 OK` |
| Index | 8 `hg38.*.ht2` files; benchmark recorded |
| Junction invariants (S.9/S.10, S.8) | `check_real_run.py` passes: one row per structural junction, every count >= 100 and equal to the summed TieCov records, every MANE-intron junction oriented by MANE strand with the MANE motif |
| S.1 | `strand_audit.tsv`: `coordinate_matches_minus_strand_mane` > 0 in the `all_mane` subset |
| Plausibility | GT-AG has the highest read-weighted frequency (`filtered_splice_pair_analysis.csv`) |
| Outputs | every figure exists; empty non-canonical/BLAST sets give placeholder figures and are **not** failures (one sample rarely reaches 100 reads at non-canonical junctions) |
| Resources | benchmark TSVs for index, align, sort, junctions, sample_analysis, blast_db, blast |

### B.12 Archive the pilot to S3 [EC2]

```bash
cd /data/nc-splice
{ git rev-parse HEAD; docker image inspect nc-splice:dev --format '{{.Id}}'
  curl -s -H "X-aws-ec2-metadata-token: $(curl -s -X PUT http://169.254.169.254/latest/api/token \
      -H 'X-aws-ec2-metadata-token-ttl-seconds: 60')" http://169.254.169.254/latest/meta-data/instance-type
} > logs/pilot1/run_info.txt
aws s3 sync results/pilot1 "s3://$BUCKET/nc-splice/runs/pilot1/results/" --exclude "*.bam" --exclude "*.bai"
aws s3 sync figures/pilot1 "s3://$BUCKET/nc-splice/runs/pilot1/figures/"
aws s3 sync logs/pilot1    "s3://$BUCKET/nc-splice/runs/pilot1/logs/"
aws s3 cp logs/ "s3://$BUCKET/nc-splice/runs/pilot1/logs/" --recursive --exclude "*" --include "pilot1_run_*.log"
# Keep the exact software too (~1.6 GB):
docker save nc-splice:dev | gzip > /data/nc-splice-image.tar.gz
aws s3 cp /data/nc-splice-image.tar.gz "s3://$BUCKET/nc-splice/images/nc-splice-$(git rev-parse --short HEAD).tar.gz"
```

To view figures on your Mac: `aws s3 sync s3://$BUCKET/nc-splice/runs/pilot1/figures/ ./pilot1_figures/`
[Mac]. Downloads from S3 to the internet cost ~USD 0.09/GB, so fetch figures and tables, not BAMs.

### B.13 Stop the instance [Mac]

```bash
aws ec2 stop-instances --instance-ids "$IID"
aws ec2 wait instance-stopped --instance-ids "$IID"
```

Once stopped, compute and the public IP are no longer billed. Both EBS volumes are still billed
(~USD 15/month for 190 GB). Restart later with `aws ec2 start-instances --instance-ids "$IID"`,
then fetch the new DNS name (B.2).

---

## Phase C — full no-ref analysis (repeatable)

### C.1 Size the instance and disk from the pilot [Mac]

ERR188060 is 15.2 M of the 472.5 M read pairs (×31). From the pilot benchmarks:

- **Alignment time** ≈ 31 × pilot `align` time. With 16 vCPU, Snakemake runs two 8-thread
  alignments at once (halves the wall time).
- **BAM space** ≈ 31 × pilot BAM size. **Peak disk** ≈ FASTQ 68 GB + all BAMs + 2–3 SAMs in flight
  (SAMs are `temp()` and sorted first) + refs/index/DBs ~20 GB + TieBrush outputs (merged and
  MANE-filtered BAMs for both styles). A **300 GB** data disk was sufficient for the v37 no-ref
  run of 17 samples. EBS volumes can grow but not shrink, and one volume can be modified only
  once every 6 hours, so pick the final size in one step.
- **TieBrush memory** is not known for 17 samples; the 1-sample `junctions_no_ref_*` max_rss is a
  lower bound. Start with **m6i.4xlarge** (16 vCPU, 64 GB, ~USD 0.77/h). Use r6i.4xlarge (128 GB,
  ~USD 1.01/h) if TieBrush runs out of memory.

```bash
# [Mac] instance stopped: change type, grow the data disk, start
aws ec2 modify-instance-attribute --instance-id "$IID" --instance-type '{"Value":"m6i.4xlarge"}'
aws ec2 modify-volume --volume-id "$VOL" --size 300
aws ec2 start-instances --instance-ids "$IID" && aws ec2 wait instance-running --instance-ids "$IID"
# [EC2] grow the filesystem to the new disk size (online, no data loss; whole-disk ext4, no growpart)
sudo resize2fs "$(findmnt -no SOURCE /data)" && df -h /data
nproc && free -g | head -2                                     # 16 vCPU, ~62 GB
```

m6i.4xlarge uses all 16 vCPU of the quota in 0.0, so no other instance can run in that region
at the same time.

Then make the 17 runs available (A.5): download from ENA, or `aws s3 sync` them from
`raw/geuvadis/fastq/` if they are already in S3.

### C.2 Run the complete no-ref analysis [EC2] [new]

```bash
cd /data/nc-splice   # in tmux
FULL=(snakemake --configfile config/config.yaml --config 'alignment_modes=[no_ref]'
      --cores 16 --resources mem_mb=60000 downloads=4)
ncs "${FULL[@]}" -n | sed -n '/^Job stats/,/^total/p'
#   expect: align 17, sort_bam 17, extract_junctions 2, no build_index_ref, no *_ref job;
#   the no-ref index and BLAST DBs from the pilot are reused (shared paths)
ncs "${FULL[@]}" 2>&1 | tee logs/v37_no_ref_run_$(date +%Y%m%d_%H%M).log
```

`run_name` stays `v37`, so a ref run added later goes into the same tree without redoing no-ref
work. Each alignment is ~31× / 17 ≈ 1.8× the pilot alignment on average (*estimate*).

### C.3 Resume after an interruption [EC2] [repo]

Snakemake skips every job whose outputs exist and are up to date.

```bash
ncs "${FULL[@]}" --unlock               # only if a previous run was killed and left a lock
ncs "${FULL[@]}" --rerun-incomplete -n  # shows what remains
ncs "${FULL[@]}" --rerun-incomplete
```

If SSH drops, the run keeps going inside tmux. If the instance stops, start it again and resume
(C.3); finished BAMs stay on the data disk. Avoid `--forcerun` / `-F` on alignment or junction
rules: they re-align samples (hours). Deleting a sorted BAM by hand does not trigger a rerun while
the junction BEDs are current, but any forced re-extraction then re-aligns that sample.

### C.4 Collect the outputs [EC2]

| What | Where |
|---|---|
| MANE tables (from the v37 GTF) | `results/v37/mane/` |
| Junction BEDs, per style | `results/v37/junctions/no_ref/{default,edge_matching}/filtered.out.junctions.bed` |
| Junction tables (threshold, motifs, MANE-selected) | `.../filtered_splice_pair_{seqs.txt,analysis.csv,selected.csv}` |
| MANE-matched non-canonical set | `results/v37/junctions/no_ref/edge_matching/conserved_non_canonical.csv` |
| XS / MANE QC | `results/v37/junctions/no_ref/strand_audit.tsv` |
| Flanks, BLAST hits and alignments | `results/v37/conservation/em_no_ref/` |
| Figures | `figures/v37/*_no_ref.png`, `figures/v37/GENCODE_V37.png` |
| Logs, alignment rates, benchmarks | `logs/v37/` (`align_no_ref_*.log`, `benchmarks/*.tsv`), `logs/v37_no_ref_run_*.log` |

```bash
ncs python3 tests/check_real_run.py --run v37 --mode no_ref --other-mode-absent   # [new]
grep -H "overall alignment rate" logs/v37/align_no_ref_*.log
```

### C.5 Archive to S3 [EC2]

```bash
cd /data/nc-splice
{ git rev-parse HEAD; docker image inspect nc-splice:dev --format '{{.Id}}'; } > logs/v37/run_info.txt
aws s3 sync results/v37 "s3://$BUCKET/nc-splice/runs/v37_no_ref/results/" \
    --exclude "*.bam" --exclude "*.bai" --exclude "*coverage.bedgraph"
aws s3 sync figures/v37 "s3://$BUCKET/nc-splice/runs/v37_no_ref/figures/"
aws s3 sync logs/v37    "s3://$BUCKET/nc-splice/runs/v37_no_ref/logs/"
aws s3 cp logs/ "s3://$BUCKET/nc-splice/runs/v37_no_ref/logs/" --recursive --exclude "*" --include "v37_no_ref_run_*.log"
# Recommended: the annotation-independent merged BAM (can be re-filtered with another MANE BED)
aws s3 cp results/v37/junctions/no_ref/edge_matching/merged.bam \
    "s3://$BUCKET/nc-splice/runs/v37_no_ref/bam/edge_matching.merged.bam" --storage-class STANDARD_IA
# Optional: per-sample sorted BAMs (needed later for per-sample QC or S.11; ~USD 0.0125/GB-month in IA)
aws s3 sync results/v37/alignment/no_ref_sorted "s3://$BUCKET/nc-splice/runs/v37_no_ref/bam/no_ref_sorted/" \
    --storage-class STANDARD_IA
aws s3 ls "s3://$BUCKET/nc-splice/runs/v37_no_ref/" --recursive --summarize --human-readable | tail -2
```

Without archived BAMs, the alignments can be rebuilt from the FASTQs (S3 or ENA), the pinned commit
and the saved Docker image, at the cost of re-aligning.

Then stop the instance (B.13) and copy the tables, figures and logs to the repository on your Mac,
where `results/`, `figures/` and `logs/` are gitignored:

```bash
# [Mac] in the repository root (~0.7 GB; S3 to the internet ~USD 0.09/GB)
aws s3 sync "s3://$BUCKET/nc-splice/runs/v37_no_ref/" ./v37_download/ --exclude "bam/*"
mkdir -p results figures logs
mv v37_download/results results/v37 && mv v37_download/figures figures/v37 \
    && mv v37_download/logs logs/v37 && rmdir v37_download
```

### C.6 Clean up and stop paying

```bash
# [EC2] (optional, before terminating) remove large intermediates already archived or reproducible
rm -f /data/nc-splice-image.tar.gz
# [Mac] terminate: the root disk is deleted; the data disk survives (DeleteOnTermination=false)
aws ec2 terminate-instances --instance-ids "$IID"
aws ec2 wait instance-terminated --instance-ids "$IID"
# [Mac] delete the data disk once everything you need is in S3 (irreversible)
aws ec2 delete-volume --volume-id "$VOL"
# [Mac] check that nothing billable is left in this region
aws ec2 describe-instances --filters Name=tag:project,Values=nc-splice \
    --query 'Reservations[].Instances[].[InstanceId,State.Name]' --output text
aws ec2 describe-volumes --filters Name=tag:project,Values=nc-splice --query 'Volumes[].[VolumeId,State,Size]' --output text
aws ec2 describe-snapshots --owner-ids self --query 'Snapshots[].[SnapshotId,VolumeSize]' --output text
aws ec2 describe-addresses --query 'Addresses[].PublicIp' --output text   # Elastic IPs (none expected)
```

S3 keeps costing ~USD 0.023/GB-month (Standard) or ~USD 0.0125/GB-month (Standard-IA): roughly
USD 2–4/month for FASTQs, references and results. FASTQs can be deleted from S3 later because ENA
keeps them and the MD5s are pinned. Check the Billing console (Cost Explorer) the next day.

## Troubleshooting

| Symptom | Cause | Fix |
|---|---|---|
| `AccessDenied ... with an explicit deny in a service control policy` | Region not allowed by an Organizations SCP | Use the allowed region for every command (0.0) |
| `run-instances` rejects m6i on a new account | Free plan | Upgrade to the Paid plan (0.0) |
| `VcpuLimitExceeded` | Regional vCPU quota | Request an increase for `L-1216C47A` in that region (0.0) |
| `ssh` times out | Public IP of the Mac changed | Add the new IP to the security group (0.5) |
| `client_loop: send disconnect: Broken pipe` | Idle SSH connection dropped | Reconnect with `ssh -o ServerAliveInterval=60 ...`, then `tmux attach -t <session>`; jobs in tmux keep running |
| New public IP / DNS after `start-instances` | Expected on every start | Get it again with `describe-instances` (B.1) |
| `download_fastq` fails with `curl exit 56` / `md5 MISMATCH` after a dropped connection | ENA connection reset mid-transfer | Rerun the download with `--keep-going` (A.5); verified files are skipped |
| `Directory cannot be locked` / incomplete files after a kill | Snakemake lock or partial outputs | C.3: `--unlock`, then `--rerun-incomplete` |
| `unzip` asks `replace ...?` | Rerunning the AWS CLI install | Use `unzip -o`; the installed CLI is unaffected |
| A deleted S3 object still costs storage | Bucket versioning keeps old versions | Delete the version too: `aws s3api delete-object --bucket "$BUCKET" --key <key> --version-id <id>` (`list-object-versions` shows the IDs) |
| Shell heredoc never ends or a command such as `[EC2]` is "not found" | A label or prompt was pasted with the command | Paste only the command lines |

## Cost overview (approximate, us-east-1 on-demand)

| Item | Rate | Pilot | Full no-ref |
|---|---|---|---|
| m6i.2xlarge / m6i.4xlarge | USD 0.38 / 0.77 per h | ~4–6 h: USD 2–3 | ~10–20 h (*estimate*): USD 8–16 |
| gp3 EBS (root 40 + data 150 → 300 GB) | USD 0.08 per GB-month | ~USD 0.5/day | ~USD 0.9/day while it exists |
| Public IPv4 | USD 0.005 per h | small | small |
| S3 Standard / Standard-IA | USD 0.023 / 0.0125 per GB-month | < USD 0.5/month | USD 2–4/month |
| Data in from ENA/GENCODE/NCBI, EC2↔S3 same region | free | | |
| Data out to the internet (downloads to your Mac) | ~USD 0.09 per GB | figures only | figures/tables only |

The biggest avoidable costs are a running but idle instance and an orphaned data volume.
Stop the instance whenever you are not using it, and delete volumes once their data is archived.
