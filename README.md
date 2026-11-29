# 网络药理学自动化体验教学平台

使用 Python 3.11 或 3.12。在解压后的项目目录执行：

```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

浏览器进入终端显示的本地地址。输入 **黄芪** 和 **type 2 diabetes**，点击「建立实验」，再用每页底部的「下一步」依次操作。也可以从侧栏返回已完成的步骤。示例库另收录丹参、甘草及 rheumatoid arthritis。疾病名忽略大小写和多余空格，未收录名称会显示提示。

## 九步实验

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

所有 OB、DL、指纹、靶点证据、关联分数、通路注释均为原创模拟数据。成分和基因使用可读名称。应用运行时只查询随包附带的 SQLite，并在本地绘图。SwissTargetPrediction 的启发体现在参考配体相似性转移，教学版使用人工 8 位指纹，不提供校准概率。GeneCards 的启发体现在带相关性分值的疾病–基因表。PPI 使用 0–1000 的模拟分值。GO/KEGG 条目采用 DEMO 编号，仅用于解释计算。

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

真实数据可通过替换 `lab/data.py` 中的提供函数接入。返回时应保留列名、映射至相同物种与规范基因符号，并记录来源、版本和阈值。结构计算扩展可从 `jobs.csv`（每对配体、受体一行）和 `grids_angstrom.csv`（每种受体一行）起步。模板中的盒中心和尺寸留空，结构、结合位点及来源由后续环节补齐。反向对接可复用一对多任务表，分子动力学应再消费已验证的构象。当前版本只生成交接文件。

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
