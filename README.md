<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/logo.png">
    <source media="(prefers-color-scheme: light)" srcset="assets/logo-light.png">
    <img src="assets/logo-light.png" width="140" alt="R5 DuoMer logo">
  </picture>
</p>

# R5 DuoMer

> 当前版本：**v1.0.0**　|　crate / CLI：`r5duomer`　|　架构：**DuoMer**（sparse 20-AA minimizer mers 负责召回 + dense R5 mers 负责排序）

**R5 DuoMer (`r5duomer`) is a Rust-based two-layer protein search tool that combines sparse raw-amino-acid minimizer retrieval with dense single-channel five-state reduced-alphabet k-mer frequency similarity scoring and candidate ranking.**

R5 DuoMer（`r5duomer`）是一个用 Rust 实现的蛋白质快速检索工具：

- **Layer 1**：在原始 20 种标准氨基酸序列上提取 Minimizer，用紧凑的压缩倒排索引做稀疏召回；
- **Layer 2**：只对召回候选做 **R5（五类简化字母表）单通道**稠密 K-mer 频率比对，使用数据库 IDF 加权、TF 频数饱和、长度归一化的加权 Jaccard / Dice / 双侧 containment 分数，并按 R5 相似性稳定排序。

> **重要边界**：输出是基于 R5 K-mer 频率分布的候选排序，**不是**比对结果，也不是已证实的直系同源/旁系同源关系。v1.0.0 不输出 E-value、Bit Score、Identity，不做完整 Smith-Waterman，不做共线链或对角线打分。

---

## 1. 总体架构

```text
                    Protein FASTA Database
                             |
                             v
             +-------------------------------+
             | Layer 1: Minimizer Seed Search |
             |                               |
             | 20-AA encoding (5 bit)         |
             | Rolling k-mer                 |
             | Minimizer selection (hash)     |
             | Compressed inverted index      |
             | Candidate retrieval (IDF)      |
             +-------------------------------+
                             |
                  Candidate protein IDs
                             |
                             v
             +-------------------------------+
             | Layer 2: R5 Dense Hash Filter  |
             |                               |
             | 20-AA -> fixed R5 mapping      |
             | Dense overlapping R5 k-mers    |
             | Query-side hash lookup         |
             | IDF / TF-cap weighting         |
             | Weighted Jaccard / Dice        |
             | Candidate ranking              |
             +-------------------------------+
                             |
                             v
                 TSV / JSON / Query Summary
```

两层职责严格分离：

| | Layer 1 | Layer 2 |
|---|---|---|
| 字母表 | 原始 20 氨基酸 | 固定 R5 五类 |
| 采样 | Minimizer（稀疏） | 全量重叠 K-mer（稠密） |
| 索引 | 压缩倒排（只存蛋白 ID，不存位置） | 数据库 K-mer document frequency |
| 作用 | 全库快速召回 + 候选预算 | 候选相似性评分 + 最终排序 |
| 分数 | `layer1_minimizer_score`（IDF 归一化种子得分） | `r5_similarity_score`（加权 Jaccard） |

第二层**只有一个 R5 通道**：没有 RAW 稠密通道，也没有把第一层分数加进第二层分数。

---

## 2. 固定 R5 映射

| R5 | 数值编码 | 原始氨基酸 |
|---|---:|---|
| `a` | 0 | D, E, K, R, H, C |
| `b` | 1 | A, L, M, Q |
| `c` | 2 | V, I, F, W, Y, T |
| `d` | 3 | P |
| `e` | 4 | N, G, S |

该分组是项目固定实验假设，代码中集中定义为 `src/alphabet/r5.rs` 的常量表，版本号写入索引元数据；**不得**按 BLOSUM 或理化性质重新分组。

- R5 K-mer 用 3 bit/符号无歧义 bit packing 生成精确整数 key（`k <= 10` 时放入 `u32`），不使用截断哈希充当身份。
- 非标准残基 `X`、`B`、`Z`、`J`、`U`、`O`、`*` 一律作为**断点**，不映射到任何 R5 类，也不参与跨越断点的 K-mer。

---

## 3. 安装

要求：Rust 1.82+（edition 2021）。依赖保持在最少集合：`clap`、`rayon`、`memmap2`、`hashbrown`、`serde`/`serde_json`、`thiserror`、`blake3`（纯 Rust 模式）。

```bash
git clone <repo> r5duomer
cd r5duomer
cargo build --release
cargo test
```

生成的可执行文件：`target/release/r5duomer`（Windows: `r5duomer.exe`）。

### Windows 说明

- 如果已安装 Visual Studio C++ 生成工具，直接用默认 `x86_64-pc-windows-msvc` 即可。
- 如果只有 MinGW/GNU 工具链，请使用 `x86_64-pc-windows-gnu`：

  ```powershell
  cargo +stable-x86_64-pc-windows-gnu build --release
  ```

- **用户目录含非 ASCII 字符时**（例如 `C:\Users\张三`），GNU `ld.exe` 无法解析 rustup sysroot 路径。请把工具链安装到纯 ASCII 路径并指向它：

  ```powershell
  $env:RUSTUP_HOME = "D:\rustup"
  rustup toolchain install stable-x86_64-pc-windows-gnu --profile minimal
  rustup component add rustfmt clippy
  D:\rustup\toolchains\stable-x86_64-pc-windows-gnu\bin\cargo.exe build --release
  ```

  仓库提供 `scripts/dev-env.ps1`，用于在当前 PowerShell 会话中设置好 `PATH` / `RUSTUP_HOME`。

`blake3` 以 `pure` 模式编译，避免在 MinGW 下编译其 C/汇编实现。

---

## 4. 快速开始

### 4.1 建库

```bash
r5duomer build \
  --db proteins.faa \
  --out proteins.r5o \
  --minimizer-k 5 \
  --minimizer-w 4 \
  --r5-k 7 \
  --threads 8
```

支持的输入扩展名：`.faa`、`.fa`、`.fasta`（大小写不敏感），`--db` 可重复指定多个文件。

建库会输出：蛋白数、残基总数、Minimizer 数、posting 数、R5 DF key 数、无种子短蛋白数、无 R5 K-mer 蛋白数、非标准残基/空序列/adjusted 重复 ID 统计、数据库 BLAKE3 指纹、耗时与索引大小。

### 4.2 检索

```bash
r5duomer search \
  --query query.faa \
  --index proteins.r5o \
  --out results.tsv \
  --summary summary.tsv \
  --summary-json summary.json \
  --tf-cap 4 \
  --max-candidates 1000 \
  --threads 8
```

### 4.3 全库候选搜索

```bash
r5duomer all-vs-all \
  --input proteomes/ \
  --out all_vs_all.tsv \
  --exclude-self \
  --threads 16
```

`--input` 接受文件或目录（递归不展开，仅目录内一级文件）。若未提供 `--index`，会先建库到 `<out>.r5o` 并保留供复用；分块查询 + 流式写出，不会把所有两两结果同时放进内存。

### 4.4 查看索引

```bash
r5duomer inspect --index proteins.r5o
```

### 4.5 R5 编码检查

```bash
r5duomer r5-encode --input query.faa --line-width 80
```

输出 FASTA 形式的 R5 字符串，断点显示为 `-`，便于人工核对映射。

---

## 5. 参数说明

### `build`

| 参数 | 默认 | 说明 |
|---|---|---|
| `--db <FASTA>...` | 必填 | 蛋白 FASTA，可重复 |
| `--out <INDEX>` | 必填 | 输出索引（建议 `.r5o`） |
| `--minimizer-k <K>` | 5 | 第一层 K-mer 长度，支持 3–12 |
| `--minimizer-w <W>` | 4 | 窗口内连续 K-mer 数，支持 1–64 |
| `--r5-k <K>` | 7 | R5 K-mer 长度，支持 4–10；DF 表随 k 建立 |
| `--on-duplicate-id <error\|rename>` | error | 重复蛋白 ID 策略；`rename` 生成 `id#2` 并在 header 记录 `id_renamed=` |
| `--species-rule <auto\|none>` | auto | 从 header 提取物种标签：`OS=` 或尾部 `[Genus species]`，否则 `unknown` |
| `--threads <N>` | 全部逻辑核 | Worker 线程数 |
| `--quiet` | 关 | 关闭进度提示 |

### `search`

| 参数 | 默认 | 说明 |
|---|---|---|
| `--query <FASTA>...` | 必填 | 查询 FASTA，可重复 |
| `--index <INDEX>` | 必填 | 由 `build` 生成的索引 |
| `--out <TSV>` | results.tsv | 主结果 |
| `--summary <TSV>` | 无 | 每条 Query 的摘要 |
| `--summary-json <JSON>` | 无 | 运行参数、指纹、峰值内存、每条 Query 摘要 |
| `--expect-fingerprint <HEX>` | 无 | 索引数据库指纹不匹配时拒绝检索 |
| `--tf-cap <N\|unlimited>` | 4 | 单条蛋白内某个 R5 K-mer 的最大计分频数 |
| `--r5-frequency-weighting <idf\|none>` | idf | `idf` 使用数据库 document frequency；`none` 为等权（仅消融实验） |
| `--max-candidates <N>` | 1000 | Layer 1 候选预算；`0` 表示不按数量截断 |
| `--min-shared-minimizers <N>` | 2 | 候选所需最少共享 Minimizer 数（Query 种子不足时自动按 Query 实际种子数收敛） |
| `--max-seed-df-ratio <R>` | 0.05 | 高频种子阈值；`skip` 策略下超过该比例的种子直接跳过 |
| `--high-frequency-policy <downweight\|skip>` | downweight | 高频种子处理方式（`skip` 仅用于性能实验，会写入摘要） |
| `--max-posting-len <N>` | 2000000 | posting 长度安全阈值，超限跳过并计数 |
| `--report-top <N>` | 0 | 每条 Query 只输出前 N 个候选；`0` 表示全部 |
| `--exclude-self` | 关 | 丢弃 target id 与 query id 相同的候选 |
| `--full-scan` | 关 | **仅消融 D**：跳过 Layer 1，直接对全库蛋白做第二层评分（慢，用于度量加速比/召回损失） |
| `--threads <N>` | 全部逻辑核 | Worker 线程数 |

### `all-vs-all`

`--input`、`--out`、`--index`（复用）、`--index-out`（默认 `<out>.r5o`）、`--exclude-self`、`--expect-fingerprint`、`--full-scan`、`--minimizer-k/-w`、`--r5-k`、`--on-duplicate-id`、`--species-rule`、`--summary`、`--summary-json`，以及 `search` 的 Layer 1/Layer 2 参数与 `--threads`。

### `inspect` / `r5-encode`

| 命令 | 参数 |
|---|---|
| `inspect` | `--index <INDEX>` |
| `r5-encode` | `--input <FASTA>...`、`--out <FILE>`、`--line-width <N>`（0 不换行） |

---

## 6. 输出字段

### 6.1 主结果 TSV

| 字段 | 含义 |
|---|---|
| `query_id` | Query 的第一个 header token |
| `target_id` / `target_header` | 候选 ID 与完整 header |
| `source_file` / `species_label` | 来源文件 basename / 从 header 提取的物种标签，无法解析时为 `unknown` |
| `layer1_shared_minimizers` | 共享的不同 Minimizer key 数 |
| `layer1_minimizer_score` | 共享 IDF 权重 / Query 全部 IDF 权重（仅用于召回预排序） |
| `layer1_candidate_rank` | Layer 1 预排序名次 |
| `r5_k` | 索引的 R5 K-mer 长度 |
| `r5_shared_kmer_keys` | 共享的不同 R5 K-mer key 数 |
| `r5_intersection_weight` | 加权交集 |
| `r5_union_weight` | 加权并集 |
| `r5_weighted_jaccard` | 加权 Jaccard |
| `r5_weighted_dice` | 加权 Dice |
| `r5_query_containment` | Query K-mer 被 Target 覆盖的加权比例 |
| `r5_target_containment` | Target K-mer 被 Query 覆盖的加权比例 |
| `r5_similarity_score` | 等于 `r5_weighted_jaccard`，最终排序主键 |
| `similarity_rank` | 最终稳定排名（1 开始） |
| `candidate_status` | `retrieved_candidate` 或 `unscored_invalid_sequence` |

排序规则：`r5_similarity_score` 降序 → `r5_query_containment` 降序 → `r5_shared_kmer_keys` 降序 → `target_id` 字典序升序。NaN（无效评分）排最后。

### 6.2 摘要

`--summary` 输出每条 Query 的长度、Minimizer 数、Layer 1 候选数、是否截断、高频/超长 posting 跳过数、Layer 2 评分/未评分候选数、实际报告数、Top-1 target 与分数、耗时。

`--summary-json` 额外包含完整参数、索引指纹、数据库规模、总耗时、峰值 RSS（无法可靠获得时为 `null`）以及标准解释声明。

---

## 7. 索引文件与校验

`.r5o` 是单一二进制文件（Little-endian），固定 256 字节头 + 对齐的分段：

```text
header       magic / 版本 / 参数 / 计数 / BLAKE3 指纹 / 分段偏移
sequences    归一化后的蛋白序列
strings      source-file 表 + 完整 header + 物种标签
proteins     48 字节定长记录（序列偏移/长度、header、物种、来源文件）
seeds        按 seed_code 升序的 (code, posting_offset, posting_count)
postings     delta + LEB128 varint 的 protein id 列表
r5_df        按 key 升序的 (r5_key, document_frequency)
```

加载时校验 magic、索引版本、AA 编码版本、R5 映射版本、参数范围、分段边界与记录数；任何不匹配都会拒绝加载，不会静默复用旧索引。`search` 使用的 `r5_k`、`minimizer_k/w` 一律来自索引本身。需要额外确认“这个索引就是那次建库的产物”时，可用 `--expect-fingerprint <HEX>`：指纹不匹配会直接报错退出。

---

## 8. 可复现性与并发

- Minimizer 哈希为固定 splitmix64，实现跨平台、跨线程一致；哈希只用于排序，匹配始终核对完整 K-mer 编码。
- 内部计数使用固定种子的确定性哈希表，浮点累加顺序固定。
- 最终排序带 `target_id` 稳定次级键，因此**相同输入、相同参数、不同线程数**下的 TSV 完全一致（集成测试会逐字节比较）。
- 每个线程复用 Query 表 / Target 表 / 加权缓冲，候选逐条扫描，结果流式写出。

---

## 9. 测试

```bash
cargo test        # 137 个单元 / 集成测试
cargo clippy --all-targets
```

覆盖：R5 映射与规格示例、Minimizer 左端 tie-break 与断点、短序列、posting 压缩往返、索引往返与损坏检测（magic/版本/分段/映射版本）、R5 bit-packing 无碰撞（5⁴ 全枚举）、稠密 K-mer 计数、IDF/TF 饱和、加权 Jaccard/Dice/containment、相同序列 1.0、排列无关性、确定性（跨线程 / 重复运行 / 字节级 TSV 一致）、CLI 建库-检索-摘要-编码全流程、重复 ID 策略、无效参数拒绝。

---

## 10. 基准结果（摘要）

详见 [docs/benchmark.md](docs/benchmark.md)（由 `scripts/benchmark.py` 生成，含完整参数与所有表格）。

参考环境：Windows / 16 逻辑核 / 8 线程 / release 构建。

| 数据集 | 规模 | 建库 | 索引 | 搜索 | 吞吐 | 峰值 RSS |
|---|---|---|---|---|---|---|
| 合成家族 | 1,200 蛋白 / 200 Query | 0.046 s | 3.54 MiB | 0.019 s | 10,560 Q/s | 11.5 MB |
| E. coli K-12（UniProt reviewed） | 4,531 蛋白 / 1.39M 残基，自搜索 | 0.087 s | 12.54 MiB | 0.418 s | 10,837 Q/s | 26.0 MB |

同一合成集上，默认 Layer 1 召回耗时 0.020 s，`--full-scan`（消融 D）耗时 1.289 s，即第一层带来约 64× 加速，且两者 Precision@1 / Recall@5 / MRR 相同。

合成家族基准（默认参数）：Precision@1 = 1.000，Recall@5 = 1.000，MRR = 1.000，候选覆盖率 100%。
E. coli 自搜索：所有 Query 的 Top-1 分数均为 1.0；Top-1 命中自身的比例为 98.5%，其余为完全相同的序列（EF-Tu 双拷贝、IS 转座酶等）在 1.0 处并列后按 `target_id` 稳定排序。

复现：

```bash
cargo build --release
python scripts/gen_synthetic.py --out data/synthetic
python scripts/benchmark.py --bin target/release/r5duomer.exe \
    --real-fasta data/ecoli_k12_reviewed.faa --out docs/benchmark.md --threads 8
```

脚本同时输出：IDF/TF-cap 消融、消融 D（`--full-scan` 全库扫描）的第一层加速比、R5 k ∈ {5,6,7,8}、Minimizer k ∈ {4,5,6} × w ∈ {3,4,5,6,8}、候选预算 {100,500,1000,5000,unlimited} 的 Precision@K / Recall@K / MRR 与耗时。

---

## 11. 已知限制

1. **Layer 1 recall 受原始序列约束**：Layer 1 只索引原始 20-AA Minimizer。若某同源蛋白在 R5 类别层面完全相同、但原始残基大量替换（例如整段同类互换），可能没有共享的原始 K-mer 而无法被召回。这是两层设计的固有权衡，`tests/end_to_end_tests.rs` 有显式用例记录该行为；可用 `--full-scan`（消融 D）在小库上量化这一损失。
2. **短蛋白**：长度小于 `minimizer_k` 的序列不产生种子，永远不会成为候选（仍保留在蛋白表中并计入统计）。
3. **候选预算**：默认 `--max-candidates 1000`，超限会截断并写入摘要；高相似但种子证据少的候选可能因此漏掉。
4. **没有比对统计量**：v1.0.0 不执行完整比对，因此没有 E-value、Bit Score、Identity、覆盖度；`r5_*` 字段是 K-mer 频率相似性。
5. **不划分直系/旁系同源**：不根据分数断层生成 ortholog/paralog 标签。
6. **物种标签**：仅做简单 header 规则提取，`unknown` 不做任何推断。
7. **内存**：`build` 会把数据库序列与 Minimizer 列表读入内存；`search` 使用 mmap 按需读取索引，峰值内存主要随单条蛋白长度和候选数增长。
8. **构建/检索参数不可混用**：`r5_k`、Minimizer 参数固定在索引中，改变后必须重新建库。

---

## 12. 项目结构

```text
r5duomer/
├── Cargo.toml / Cargo.lock
├── README.md / LICENSE
├── assets/
│   ├── logo.png        (dark-theme badge)
│   └── logo-light.png  (light-theme badge)
├── docs/
│   ├── algorithm.md
│   └── benchmark.md
├── scripts/
│   ├── benchmark.py
│   ├── dev-env.ps1
│   ├── evaluate_ranking.py
│   └── gen_synthetic.py
├── src/
│   ├── main.rs / lib.rs / cli.rs / commands.rs / error.rs / search.rs
│   ├── alphabet/  (aa20.rs, r5.rs)
│   ├── fasta/     (reader.rs, record.rs)
│   ├── minimizer/ (encode.rs, select.rs)
│   ├── index/     (builder.rs, format.rs, posting.rs, reader.rs)
│   ├── candidate/ (retrieve.rs)
│   ├── r5hash/    (kmer.rs, query_table.rs, frequency.rs, matched.rs)
│   ├── scoring/   (weighted_similarity.rs)
│   ├── result/    (tsv.rs, summary.rs)
│   └── util/      (compression.rs, fingerprint.rs, hash.rs, meminfo.rs)
└── tests/         (fasta, r5_mapping, minimizer, index_roundtrip, dense_hash,
                    weighted_similarity, end_to_end, cli)
```

`r5hash/matched.rs` 对应方案中的 `match.rs`（`match` 是 Rust 关键字），职责不变。

## 13. 许可

MIT，见 [LICENSE](LICENSE)。
