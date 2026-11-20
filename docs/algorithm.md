# R5 DuoMer 算法说明（v1.0.0）

本文档描述 **R5 DuoMer v1.0.0** 的**实际实现**。所有参数名与 CLI 一致，所有分数定义与 `src/scoring/weighted_similarity.rs` 一致。

---

## 1. 输入与归一化

只接受蛋白质 FASTA（`.faa` / `.fa` / `.fasta`，扩展名大小写不敏感），可给出多个数据库文件或查询文件。统一归一化规则（数据库与查询相同）：

1. 序列字母转大写；
2. 删除所有空白、`-`（gap）与 `.`（pseudo-gap）；
3. 其余字节原样保留。

保留 `X`、`B`、`Z`、`J`、`U`、`O`、`*` 等字符是为了让序列长度等于真实残基数量，并让统计能报告非标准残基。它们在两层算法中**都是断点**：

- 不映射到 20-AA 编码，不进入任何 K-mer；
- 不映射到 R5 类，不进入任何 R5 K-mer。

`>` 开头为空 header、header 之前出现序列、连续重复蛋白 ID 都会给出明确错误。重复 ID 可用 `--on-duplicate-id rename` 改为 `id#2`，新 header 形如 `id#2 <原 header 其余部分> id_renamed=id`。

物种标签只做简单规则提取：优先 `OS=`（UniProt 风格，截到 ` OX=`/` GN=`/` PE=`/` SV=` 之前），否则取 header 末尾的 `[Genus species]`，都无法解析时为 `unknown`。不推断物种关系。

---

## 2. Layer 1：原始氨基酸 Minimizer 检索

### 2.1 20-AA 编码

固定编码（`aa_encoding_version = 1`）：

```text
A=0  C=1  D=2  E=3  F=4
G=5  H=6  I=7  K=8  L=9
M=10 N=11 P=12 Q=13 R=14
S=15 T=16 V=17 W=18 Y=19
```

每个残基 5 bit，编码进 `u64`。蛋白质不需要反向互补，因此没有 canonical k-mer。

### 2.2 K-mer 与 Minimizer 选择

参数：`k`（种子长度）、`w`（窗口内连续 K-mer 数）。

对每个**连续有效区段**（被断点分隔）：

1. 滚动计算全部 `L - k + 1` 个 K-mer 的 5-bit 打包编码；
2. 每个编码经固定 splitmix64 混合得到 64-bit 哈希 `h(code)`；
3. 若 K-mer 数 `< w`：取全段最小哈希的一个 K-mer（leftmost tie-break），保证短蛋白也进入索引；
4. 否则对每个长度为 `w` 的连续窗口取最小哈希 K-mer（哈希相同取最左位置）；相邻窗口选中同一位置时只输出一次；
5. 段内结果按 `code` 排序去重后，作为该蛋白的种子集合（一个蛋白对同一 code 只贡献一次 posting）。

哈希**只用于选择顺序**。索引中保存完整打包编码 `seed_code`，匹配时用编码相等判断，不使用 64-bit 哈希判等。

### 2.3 倒排索引

- 所有 `(seed_code, protein_id)` 对按 `(seed_code, protein_id)` 排序；
- 相同 `seed_code` 的 protein id 连续排列成一个 posting list，只存 protein id，不存位置；
- posting 用 **delta + LEB128 varint** 压缩；
- 种子目录为 `(seed_code: u64, posting_byte_offset: u64, posting_count: u64)`，按 `seed_code` 升序，可用二分查找；
- `posting_count` 同时就是该种子的 document frequency `df(seed)`。

索引文件结构（Little-endian，256 字节定长头 + 8 字节对齐分段）：

```text
header      magic "R5DUOMER", index_version, aa_encoding_version,
            r5_mapping_version, r5_k, minimizer_k, minimizer_w,
            protein_count, residue_count, seed_count, posting_count,
            r5_df_count, source_file_count, blake3 指纹[32], 各分段偏移/长度
sequences   归一化序列拼接
strings     source-file 表 + 完整 header + 物种标签
proteins    48 字节定长记录
seeds       24 字节定长记录（按 code 升序）
postings    varint 压缩 posting
r5_df       12 字节定长记录（按 key 升序）
```

加载时校验 magic、`index_version`、AA 编码版本、R5 映射版本、参数范围、`protein_count * 48 == protein_section_len`、`seed_count * 24 == seed_section_len`、`r5_df_count * 12 == r5_df_section_len`、每个分段都在文件内。任何不匹配都返回 `IndexIncompatible` / `IndexFormat`，不会静默复用。

### 2.4 候选召回

对一条 Query：

1. 提取其不同 Minimizer code 集合（排序去重）；
2. 对每个 code 二分查找种子目录；`df = posting_count`；
3. `IDF(seed) = ln((N + 1) / (df + 1)) + 1`，`N` 为数据库蛋白数；未出现的 code 按 `df = 0` 计；
4. Query 总权重 `W_Q = Σ IDF(code)`；
5. 对每个 posting，累加候选的 `shared_minimizers` 与 `shared_idf_weight`；
6. `layer1_score = shared_idf_weight / W_Q`；
7. 过滤 `shared_minimizers < min_shared`（若 Query 不同种子数小于该阈值，阈值自动降为该数，最小为 1）；
8. 按 `(layer1_score 降序, shared_minimizers 降序, protein_id 升序)` 排序；
9. `--max-candidates` 非 0 时截断，并记录 `truncated`、`candidates_before_cutoff`。

高频种子策略：

- `--high-frequency-policy downweight`（默认）：不跳过，依靠 IDF 自然降权；`--max-seed-df-ratio` 仅用于统计与报告；
- `--high-frequency-policy skip`：`df / N > ratio` 的种子不扫描 posting，并计入 `skipped_high_frequency`；
- 超过 `--max-posting-len` 的 posting 一律跳过并计入 `skipped_oversized_postings`（安全检查，防整数/内存问题）。

第一层不使用种子位置、共线链、对角线一致性，也不产生 E-value/Bit Score/Identity。

### 2.5 消融模式 D：全库扫描

`search` / `all-vs-all` 提供 `--full-scan`：跳过第 2.4 节的全部逻辑，把数据库中的每个蛋白都作为候选交给第二层评分。该模式**只用于消融实验和度量第一层召回损失**：

- `layer1_shared_minimizers = 0`、`layer1_minimizer_score = 0`，`layer1_candidate_rank` 为蛋白表顺序；
- 摘要中 `layer1_full_scan = true`、`full_scan = true`，便于审计；
- 时间复杂度为 `O(N * L_t)`，仅适合小规模数据库。

默认流程永远走 Layer 1 + Layer 2 两层结构。

---

## 3. Layer 2：R5 稠密 K-mer 相似性

### 3.1 R5 编码

固定映射（`r5_mapping_version = 1`）：

```text
D E K R H C -> a -> 0
A L M Q     -> b -> 1
V I F W Y T -> c -> 2
P           -> d -> 3
N G S       -> e -> 4
```

其余字符为断点。R5 字符串示例：

```text
Original:  M V H A G L K P T N D E R F Y
R5:        b c a b e b a d c e a a a c c
```

### 3.2 打包与稠密提取

- 每个 R5 符号 3 bit，`key = (((r0 << 3) | r1) << 3 | r2) ...`
- `r5_k ∈ [4, 10]`，30 bit 放入 `u32`；不同 R5 K-mer 必有不同 key（无截断哈希）。
- 对 Query 与 Target 都提取**全部重叠窗口**，不做 Minimizer、不做采样。
- 断点会重置滚动窗口，K-mer 不跨越断点。

### 3.3 频数与权重

对每条序列统计 `tf(key)`。计分时：

```text
tf_sat(key) = min(tf(key), tf_cap)         # tf_cap = unlimited 时不截断
IDF(key)    = ln((N + 1) / (df_r5(key) + 1)) + 1
w(key)      = IDF(key)                     # 或 --r5-frequency-weighting none 时为 1
```

`df_r5(key)` 在 `build` 阶段统计：**每条蛋白对同一个 key 最多贡献一次**，因此与蛋白内重复窗口数无关。`r5_k`、R5 映射版本与数据库指纹都绑定在索引中。

### 3.4 加权交集与相似性

```text
Q_weight      = Σ w(key) * tf_sat_Q(key)
T_weight      = Σ w(key) * tf_sat_T(key)
Intersection  = Σ w(key) * min(tf_sat_Q(key), tf_sat_T(key))
Union         = Σ w(key) * max(tf_sat_Q(key), tf_sat_T(key))
```

```text
r5_weighted_jaccard   = Intersection / (Union + eps)
r5_weighted_dice      = 2 * Intersection / (Q_weight + T_weight + eps)
r5_query_containment  = Intersection / (Q_weight + eps)
r5_target_containment = Intersection / (T_weight + eps)
r5_similarity_score   = r5_weighted_jaccard
```

`eps = 1e-12`。所有分数被限制在 `[0, 1]`。若 `Q_weight == 0` 或 `T_weight == 0`（该侧没有任何有效 R5 K-mer），分数记为 `NaN`，状态为 `unscored_invalid_sequence`，绝不会被当作高分。

**明确不存在的东西**：

- 不保存 K-mer 位置，不产生位置配对 hit；
- 不做共线链、对角线一致性、位置链式 DP；
- 不构建 RAW 20-AA 稠密通道，不把 Layer 1 分数与 Layer 2 分数相加；
- 不把分数命名为 `identity`、`bit_score`、`evalue`。

### 3.5 排序

对同一 Query 的全部 Layer 1 候选：

1. `r5_similarity_score` 降序（`NaN` 视为最小，排最后）；
2. `r5_query_containment` 降序；
3. `r5_shared_kmer_keys` 降序；
4. `target_id` 字典序升序。

`similarity_rank` 从 1 连续编号；`--report-top > 0` 只影响输出行数，不影响 `scored_count` / `unscored_count`。

---

## 4. 复杂度

记一条序列长度 `L`，数据库蛋白数 `N`，Query 种子数 `S`，候选数 `C`，平均候选长度 `L_t`，R5 K-mer 长度 `k_r5`。

- Minimizer 提取：`O(L * w)`（`w ≤ 64`，实现为标量正确版本；可选择后续用单调队列优化）。
- Layer 1：`O(S log N + Σ posting_len)`，posting 只解码 protein id。
- Layer 2 单候选：`O(L_t + |table_Q| + |table_T|)` 次哈希操作；IDF 通过 `r5_df` 二进制查找，约 `log(df_count)`。
- 排序：`O(C log C)`。
- 建库：`O(total_residues * w + P log P)`，`P` 为种子-蛋白对总数。

---

## 5. 确定性与并发

- Minimizer 哈希固定、无随机种子；leftmost tie-break。
- R5 key 是精确 bit packing。
- 内部 `HashMap` 使用固定种子 hasher（`src/util/hash.rs`），迭代与浮点累加顺序稳定。
- Query 并行（Rayon），每个线程复用 Query 表 / Target 表 / 加权缓冲；结果按输入顺序收集。
- 最终排序包含 `target_id` 全序键，因此不同线程数输出逐字节一致（`tests/end_to_end_tests.rs` 与 `tests/cli_tests.rs` 均包含该断言）。

---

## 6. 与方案文档的对应关系

| 方案要求 | 实现位置 |
|---|---|
| 20-AA 编码与 Minimizer | `src/alphabet/aa20.rs`、`src/minimizer/{encode,select}.rs` |
| 压缩倒排索引、mmap、指纹校验 | `src/index/{builder,format,posting,reader}.rs`、`src/util/{compression,fingerprint}.rs` |
| Layer 1 候选评分与预算 | `src/candidate/retrieve.rs` |
| R5 映射与稠密 K-mer | `src/alphabet/r5.rs`、`src/r5hash/{kmer,query_table,matched}.rs` |
| IDF / TF 饱和 | `src/r5hash/frequency.rs`、`src/scoring/weighted_similarity.rs` |
| 加权 Jaccard / Dice / containment | `src/scoring/weighted_similarity.rs` |
| 稳定排序与结果输出 | `src/search.rs`、`src/result/{tsv,summary}.rs` |
| 参数与命令 | `src/cli.rs`、`src/commands.rs` |
| 基准与消融脚本 | `scripts/benchmark.py`、`scripts/gen_synthetic.py`、`scripts/evaluate_ranking.py` |

---

## 7. 边界行为速查

| 情况 | 行为 |
|---|---|
| 序列长度 < `minimizer_k` | 无种子，不会被召回；蛋白仍在蛋白表中，计入 `proteins without minimizer seeds` |
| `0 < K-mer 数 < w` | 取全段最小哈希种子 1 个 |
| 断点 | 分段，K-mer 不跨断点 |
| 空序列 | 保留记录，计入 `empty_records`，无种子无 K-mer |
| 重复 ID（默认） | 构建失败并报告前 10 个重复 ID |
| 重复 ID（rename） | `id#2` 形式重命名，header 记录 `id_renamed=` |
| 查询无种子 | 0 候选，摘要 `query_minimizers=0`，不静默扫描全库 |
| 候选无 R5 K-mer | 分数 `NaN`，状态 `unscored_invalid_sequence` |
| 索引版本/参数/指纹不符 | 拒绝加载 |
| 高频种子 | IDF 降权；`skip` 策略下跳过并计数 |
| posting 超阈值 | 跳过并计数，不溢出 |
| 空数据库 | 构建失败（`no FASTA records`） |
| 损坏 FASTA | 报告行号与原因 |
