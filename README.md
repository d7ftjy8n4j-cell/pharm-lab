# 网络药理学实验室

使用 Python 3.11 或 3.12。在解压后的项目目录执行：

```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

## 科研模式

首页默认选择「科研 · 公开数据」。可选原有 10 味药材和文献补充的黄芪；疾病来源可选 134 个 Hetionet 标识，或输入 Open Targets 平台收录的疾病 ID。首个可复算案例为**甘草 × type 2 diabetes mellitus（DOID:9352）**。点击「建立科研项目」，依次查看九个页面，最后下载科研结果 ZIP。首次运行需要访问下列来源。

| 步骤 | 数据与方法 | 可追溯的信息 |
|---|---|---|
| 成分筛选 | 按所选药材独立读取 TCMSP 成分导出，可设 OB、DL 下限；缺失值不通过 | MOL_ID、数据库估算属性和筛选标记 |
| 成分靶点 | 使用该药材原始关联文件，与固定版人类 reviewed UniProt 主蛋白名称精确匹配；排除歧义，可限定上游 validated 记录 | 原蛋白名、UniProt 登录号、基因符号、SVM/RF 与原始证据标签、排除原因 |
| 疾病靶点 | 按 DOID 读取 Hetionet v1.0 整合证据；与相同 UniProt 快照的主符号或唯一别名对齐 | 原 Entrez ID、原始符号、来源、许可字段与映射审计 |
| 交集与网络 | 基因取交集。按人类标识请求 STRING v12.0 functional，仅接受 preferred name 一致的映射；不扩展邻居。请求下限 150/1000，本地再筛边 | 完整响应、映射失败记录、输入符号及孤立节点、实际用边 |
| 排序与富集 | 无权拓扑等权平均名次；使用 Enrichr 发布的 GO Biological Process 2023 与 KEGG 2021 Human 全库做单侧超几何检验，每库独立 BH 校正 | 全部可检验条目（含零命中）、背景成员、N/n/K/k、命中基因、原始 p 与校正 q |
| 分子对接 | 生成批量清单，或在网页确认一对配体和受体、指定搜索盒并运行 Vina | 可旋转的候选姿势、预测分数、日志与含输入结构的独立 ZIP |

背景可选每库已注释基因，或本次入选成分的可映射靶点与每库注释基因的交集。后者检验疾病交集相对于该药材候选靶点的富集。仅检验背景内至少含一个基因的条目。气泡图按 q、p 顺序显示最多 20 项，筛选视图不改变多重检验范围。基因集成员按快照符号精确匹配，历史命名与覆盖差异会影响结果。数据库关联、拓扑名次与富集结果适合生成待验证假设。

### 选择证据来源并比较两次运行

黄芪成分读取欧洲 PMC 全文 XML 中的表 1（19 项，上游已预筛选）。选择黄芪时，平台用这些成分的 MOL_ID 在 10 份固定 TCMSP 靶点导出中查找相同化合物。其他药材可在首页勾选相同选项。原始记录的 source_file 随证据导出，同一条关系跨文件重复不能算作独立验证。筛选后没有匹配靶点的化合物仍在成分表内。[黄芪表 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7275212/)

Open Targets 接受疾病页中的本体 ID。直接查询使用 enableIndirect=false；勾选包含后代时，再以 true 独立查询。两组按综合分降序分页，并应用同一最低分。只在第二组达到门槛的行显示为“仅含后代的查询达阈值”。此分类包括直接分数低于门槛的情形。每页保存版本、来源分项及原始 JSON。网络失败或版本不一致会中止该步。[API 与元数据](https://api.platform.opentargets.org/)

末页上传既往科研结果 ZIP，可查看成分靶点、疾病靶点和交集的新增、移除、证据变化，以及两次采用的阈值、来源 URL 和 SHA-256。不同药材、疾病或参数也会改变结果，比较面板同时列出两次设置。v1 包仍可用于比较及离线复算。

### 在网页运行 AutoDock Vina

Streamlit Community Cloud 使用根目录的 `packages.txt` 安装系统程序。本地需将 `vina` 和 `obabel` 加入 PATH。Debian/Ubuntu 可使用 `sudo apt install autodock-vina openbabel`。教学模式仍可离线生成输入模板。

在科研模式第九步选择成分和人类受体。默认「在线获取」依据本项目的人类 UniProt 登录号检索 RCSB 实验结构，按成分名称检索 PubChem。可指定四位 PDB ID 或数字 CID 缩小范围，显式 CID 需核对化合物身份。选择实体、链和配体后点击「载入选定结构」，服务器直接读取单模型 PDB 和 PubChem 三维 SDF。也可切换「上传文件」。

口袋可手动输入，或选择下载结构中的参考分子，用其重原子几何中心预填坐标。参考分子距指定链至少一个原子在 5 Å 内、至少含 6 个重原子；识别使用空白或 A 替代构象，候选物可能含添加剂。确认结构身份、口袋及盒长后才会启动后台任务。对接 ZIP 包含实际下载的字节，run.json 记录来源 URL、抓取时间、SHA-256、PDB 实体、链、UniProt、PubChem CID、InChIKey 以及参考口袋和实际运行参数。仅提供 mmCIF 的条目、多模型结构或缺少 PubChem 三维构象时可改选条目或使用上传入口。

例如，项目中已有 DAPK1 和槲皮素时，可指定 5AUW、CID 5280343，选择链 A 和 QUE A 400。当前条目的参考中心为 (−22.774, 3.647, −9.287) Å。[RCSB 5AUW](https://www.rcsb.org/structure/5AUW) · [PubChem 槲皮素](https://pubchem.ncbi.nlm.nih.gov/compound/5280343)

可以直接使用已准备的 PDBQT，或上传单模型 PDB、带 3D 标记的单分子 SDF，由服务器调用 Open Babel 转换。内置转换简化了受体与配体准备：仅保留指定链的 ATOM 记录，采用 pH 7.4；涉及金属、辅因子或特殊质子化状态的体系可直接使用经审核的 PDBQT。

每个 Streamlit 进程最多同时运行两项任务；每项占一个 CPU，Vina 搜索限时 10 分钟。临时目录在任务结束时清理。任务及下载结果属于当前会话，服务重启或会话丢失时需重新提交。计算结束后可在三维图中逐一选择姿势，并下载原始结构、准备后的结构、姿势、参数、版本与日志。预测分数用于提出结合假设；实验亲和力需另行测定。[Vina 文档](https://autodock-vina.readthedocs.io/en/stable/)

### 复算与来源

ZIP 中的 `sources/` 保存实际使用的原始字节，`experiment.json` 记录请求参数、来源 URL、UTC 抓取时间、SHA-256、分析版本和软件版本，`tables/` 保存结果和映射审计。换案例时清除前一案例的结果。对同一导出包，在项目目录运行：

```bash
python replay.py research-experiment.zip
python -m unittest discover -s tests
```

复算程序离线核对原始文件的摘要，再重建并比对 12 张表。所有研究来源均为明确版本或带年份的公开快照；下载时间与原始数据库版本分别记录。历史快照的覆盖范围有限。发表时应说明数据版本、阈值、背景与映射损失，引用原始来源。

- 药材、成分、靶点与人类 UniProt 快照取自仓库的原始 Input 文件，药材查询独立于疾病选择。[输入数据与固定提交](https://github.com/mugpeng/Network-pharmacology-simple-tutorial/tree/f331fe598d329a0f918d21d6b4e3e7cc581028d7/Input)
- 疾病目录来自固定版 DaG-association.tsv 的 DOID 和名称。上游证据及各行许可随导出保留。[Hetionet 疾病关联](https://github.com/dhimmel/integrate/blob/93feba1765fbcd76fd79e22f25121f5399629148/compile/DaG-association.tsv)
- 网络边表示蛋白功能关联，可以含间接关系。[STRING v12.0 API](https://version-12-0.string-db.org/help/api/)
- 分别下载两个命名基因集，在本地重算统计量。[Enrichr Libraries](https://maayanlab.cloud/Enrichr/#libraries)

## 教学模式

在首页选择「教学 · 模拟数据」。输入 **黄芪** 和 **type 2 diabetes**，点击「建立实验」，再用每页底部的「下一步」依次操作。也可以从侧栏返回已完成的步骤。示例库另收录丹参、甘草及 rheumatoid arthritis。疾病名忽略大小写和多余空格，未收录名称会显示提示。

## 教学模式九步实验

| 步骤 | 输入与操作 | 可检查的输出 |
|---|---|---|
| 1 数据准备 | 提交中药、疾病英文名 | 当前案例 |
| 2 成分筛选 | SQLite 中按 OB ≥ 30%、DL ≥ 0.18 同时筛选 | 原始成分、临界值和排除记录 |
| 3 药物靶点 | 入选成分与参考配体的教学位指纹做 Tanimoto 匹配 | 成分、候选基因、参考配体、相似度 |
| 4 疾病靶点 | 查询人类基因关联表并按相关性排序 | 基因与模拟分值 |
| 5 交集 | 统一基因符号后进行集合运算 | 韦恩图及三个区域的成员 |
| 6 PPI | 在交集诱导子图内按模拟 STRING 风格分数筛边 | 可拖动 Pyvis 图、边表、孤立节点 |
| 7 核心靶点 | 对度数、介数、接近中心性分别取名次再求平均 | 逐节点指标和排序 |
| 8 富集 | 逐库计算单侧超几何检验与 BH 校正 | GO / KEGG 气泡图、命中基因和完整检验表 |
| 9 分子对接 | 选择配体与受体并生成文件 | 配对清单、网格模板、全部中间表及参数快照 |

需求清单的“靶点预测”拆为两页，PPI 网络与中心性排序也拆为两页，形成九步。第 8 步使用全部交集，与 PPI 阈值及核心靶点排名独立。

默认案例可用于验收：5 个成分中有 3 个入选，其中芒柄花素恰好满足两项临界值。药物和疾病共有 5 个靶点；在 PPI 门槛 700 时显示 5 条边。末页默认以 3 个成分配对排名前三的受体，共 9 个待准备任务。

在 Cytoscape 中导入末页 ZIP 的 `tables/network_edges.csv`，将 source、target 设为源和目标，再按 id 导入 `tables/network_nodes.csv`，即可按 type 区分中药、成分和基因。PPI 边表及全部排名（含孤立节点）单独导出。

## 教学数据与结果解释

所有 OB、DL、指纹、靶点证据、关联分数、通路注释均为原创模拟数据。成分和基因使用可读名称。教学模式运行时只查询随包附带的 SQLite，并在本地绘图。SwissTargetPrediction 的启发体现在参考配体相似性转移，教学版使用人工 8 位指纹，不提供校准概率。GeneCards 的启发体现在带相关性分值的疾病–基因表。PPI 使用 0–1000 的模拟分值。GO/KEGG 条目采用 DEMO 编号，仅用于解释计算。

富集的背景为该集合全部有教学注释的基因，输入为交集与此背景的交集。每类的全部条目（含零命中）共同做 BH 校正。图中可观察有命中的条目，包括未达显著性的条目。拓扑排名是教学用的等权平均名次，生物学重要性需要独立证据。

## 代码入口

| 文件 | 职责 |
|---|---|
| `app.py`、`pages/` | Streamlit 九页导航与各步教学界面 |
| `lab/workflow.py` | 会话数据、前置步骤检查、逐页导航及 CSV 下载 |
| `lab/data.py` | 参数化只读 SQL；查询按数据库版本、SQL、参数通过 st.cache_data 缓存 |
| `data/seed.sql`、`data/teaching.sqlite3` | 可读的建表与种子数据，以及已建好的数据库 |
| `lab/analysis.py` | 指纹检索、集合、PPI、中心性、富集，独立于界面 |
| `lab/charts.py`、`lab/network.html` | 韦恩图、Pyvis 离线 HTML 及 Plotly 气泡图 |
| `lab/docking.py` | 配对组合、任务表与 ZIP 输入文件，便于接入独立 worker |

`st.session_state["results"]` 属于当前浏览器会话。在页面之间保留中间表，提交不同的有效案例会清空旧结果；调整 PPI 门槛会使旧排名和对接选择失效。刷新浏览器可能启动新会话，末页 ZIP 可保存完整记录。

真实数据可通过替换 `lab/data.py` 中的提供函数接入。返回时应保留列名、映射至相同物种与规范基因符号，并记录来源、版本和阈值。结构计算扩展可从 `jobs.csv`（每对配体、受体一行）和 `grids_angstrom.csv`（每种受体一行）起步。模板中的盒中心和尺寸留空，结构、结合位点及来源由后续环节补齐。反向对接可复用一对多任务表，分子动力学应再消费已验证的构象。教学模式生成交接文件，科研模式也支持在服务器上运行单对结构。

## 上游实现对照

下表给出核对过的源码路径。项目独立实现了适合课堂规模的子集。

| 仓库 | 已核对的文件 | 对应设计 |
|---|---|---|
| YuLab-SMU/TCMDATA | [R/PPI_utils.R](https://github.com/YuLab-SMU/TCMDATA/blob/a336ba45c46cd3535107985e89bd2c4e96cd5b6f/R/PPI_utils.R)、[R/target_weighted.R](https://github.com/YuLab-SMU/TCMDATA/blob/a336ba45c46cd3535107985e89bd2c4e96cd5b6f/R/target_weighted.R) | 置信分筛边、疾病证据排序；本项目以三种中心性的平均名次演示优先级。 |
| tcmlab/TCMNP | [R/tcm_net.R](https://github.com/tcmlab/TCMNP/blob/9493b51e88fb90067d4d2b23b866919d5594759a/R/tcm_net.R)、[R/ppi_plot.R](https://github.com/tcmlab/TCMNP/blob/9493b51e88fb90067d4d2b23b866919d5594759a/R/ppi_plot.R) | 从成分–靶点关系和带权边表生成图，节点大小映射度数。 |
| yangpluszhu/tcmnpas | [R/BatchDock.R](https://github.com/yangpluszhu/tcmnpas/blob/f33161bf271e50877ca2d9fff1a7e0a758d36136/R/BatchDock.R) | 参照 cross 模式的配体 × 受体组合，导出输入清单。 |
| mugpeng/Network-pharmacology-simple-tutorial | [01-TCMSP.Rmd](https://github.com/mugpeng/Network-pharmacology-simple-tutorial/blob/f331fe598d329a0f918d21d6b4e3e7cc581028d7/01-TCMSP.Rmd)、[02-Enrichment.Rmd](https://github.com/mugpeng/Network-pharmacology-simple-tutorial/blob/f331fe598d329a0f918d21d6b4e3e7cc581028d7/02-Enrichment.Rmd)、[03-Network.Rmd](https://github.com/mugpeng/Network-pharmacology-simple-tutorial/blob/f331fe598d329a0f918d21d6b4e3e7cc581028d7/03-Network.Rmd)、[sipder.ipynb](https://github.com/mugpeng/Network-pharmacology-simple-tutorial/blob/f331fe598d329a0f918d21d6b4e3e7cc581028d7/sipder.ipynb)、[operation_cytoscape.md](https://github.com/mugpeng/Network-pharmacology-simple-tutorial/blob/f331fe598d329a0f918d21d6b4e3e7cc581028d7/operation_cytoscape.md) | 按药材整理成分及靶点、统一基因符号、分库富集，以节点标识和 source/target 边表衔接 Cytoscape。 |
| Shiqi-Wu/TCM-NetMiner | [codes/Filter.py](https://github.com/Shiqi-Wu/TCM-NetMiner/blob/670c511bca71c029553c1fd780c151592d24a8ed/codes/Filter.py)、[codes/TCMSP.py](https://github.com/Shiqi-Wu/TCM-NetMiner/blob/670c511bca71c029553c1fd780c151592d24a8ed/codes/TCMSP.py) | 关联成分属性与靶点，按 OB、DL 共同筛选；本项目保留边界值。 |
| shujuecn/TCMSP-Spider | [src/search_save_herbs.py](https://github.com/shujuecn/TCMSP-Spider/blob/01ef9f17918af766a6a056432a9ed70888622eab/src/search_save_herbs.py) | 按药名清单批量整理数据的思路，落实为一次预置多药材数据、按药名查询。 |
| idd-lab/network_pharmacology_framework | [2. Reverse Docking/Reverse Docking Procedure/11_Reverse_Docking.py](https://github.com/idd-lab/network_pharmacology_framework/blob/e2923a9d5ffec865a3326574e5edd3855833eeb5/2.%20Reverse%20Docking/Reverse%20Docking%20Procedure/11_Reverse_Docking.py)、[README.md](https://github.com/idd-lab/network_pharmacology_framework/blob/e2923a9d5ffec865a3326574e5edd3855833eeb5/README.md) | 独立组织受体、网格、构象和日志。初始版本仅保留批任务的数据边界，动力学为后续扩展。 |
