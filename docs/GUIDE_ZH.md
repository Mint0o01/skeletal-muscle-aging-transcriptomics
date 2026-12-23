# 从 36 份肌肉样本到一条可以核查的研究结论

## 先看结论

老年组的呼吸链（respiratory chain）相关基因平均表达较低，性别校正后的差值为 −0.703，置换检验（permutation test）校正后的 q 值为 0.0063。这里的差值是各基因标准化表达的平均值之差。它不能换算为线粒体功能下降 70.3%。

## 1　为什么选择股外侧肌

研究的问题是不同年龄组在同一块肌肉组织中的基因表达是否有差异。股外侧肌（vastus lateralis）是股四头肌的一部分，容易把能量代谢相关假设与骨骼肌衰老联系起来。[GSE25941](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25941) 的每个人只贡献一份静息状态下的同部位活检。年轻组 15 人、老年组 21 人，两组均包含男性和女性。这种设计适合比较年龄组。它没有测量同一个人从年轻到老年的变化，也无法直接解释脑、皮肤或全身的衰老。

## 2　运行环境与数据检查

在项目根目录使用 Python 3.12 创建虚拟环境（virtual environment）。如果安装了多个 Python 版本，先核查版本。

```bash
python3.12 --version
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m aging.run
```

第一次运行自动下载 NCBI 的[表达矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE25nnn/GSE25941/matrix/GSE25941_series_matrix.txt.gz)和[探针注释](https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz)。如果下载受限，可以用浏览器下载这两个文件，保留原名和压缩格式，放进 `data/raw/`，再运行 `python -m aging.run --offline`。校验失败时先核对文件版本，切勿直接跳过校验。

检查 `data/cohort.csv` 中的 GSM 编号和标题。标题最后的数字代表受试者编号。年龄只有 Young 和 Old 两类，因此不能估计每增加一岁表达会变化多少。

## 3　从探针到基因

这批数据由 Affymetrix 微阵列（microarray）产生，已进行 MAS 5.0 全局缩放。代码用 log₂(信号强度 + 1) 压缩偏态和极大值。54,675 个探针集中，42,891 个通过映射规则。同一基因有多个探针集时取中位数，最终得到 20,843 个基因。GLB1 唯一相关探针还指向 TMPPE，所以被排除。缺失不能解释成表达为零。

## 4　先看质量控制，再看差异

打开 `results/figures/qc_pca.png`。左侧箱线图展示样本的表达分布，右侧主成分分析（principal component analysis，PCA）展示样本间的主要差异。PC1 和 PC2 合计只解释约 13.9% 的变异。两组有重叠，不能把这张图当作准确预测年龄的证据。

对每个基因拟合普通最小二乘回归（ordinary least squares，OLS）。在性别相同的模型条件下，年龄组系数表示老年组减去年轻组的平均差。检查 `results/genes.csv` 中的 effect、ci_low、ci_high、p、q。q 为 Benjamini–Hochberg 校正后的 p 值。这里使用全体基因进行校正，不能只挑感兴趣的基因重新计算显著性。

## 5　如何解释标志物和富集结果

三个预选基因集（gene sets）共覆盖 31 个可测标志物。每个基因先在 36 人中标准化，再按基因集取每人的均值。在性别分层内随机打乱年龄标签 9,999 次，三个检验单独进行多重校正。用 `results/panels.csv` 的 perm_q 判断是否达标。

| 基因集 | 组间差值 | 置换 q 值 | 解读 |
|---|---:|---:|---|
| 细胞衰老（cellular senescence） | +0.397 | 0.0633 | 证据不足。常规模型区间与校正后的置换检验用途不同 |
| 炎症（inflammation） | +0.213 | 0.2904 | 不能确认整组基因升高 |
| 呼吸链（respiratory chain） | −0.703 | 0.0063 | 老年组整体表达较低 |

单个基因 CDKN1A 和 C1QB 升高，不能单凭这两个结果认定整个衰老或炎症过程都增强。过度代表分析（over-representation analysis）显示，345 个表达较低的基因中有 3 个属于呼吸链面板，分别是 COX5A、CYC1、UQCRC1。该检验和面板分析使用相同样本。

## 6　检查统计结果是否可靠

主模型得到 877 个显著基因。采用异方差稳健标准误（HC3 robust standard errors）后有 518 个，其中 517 个与主模型重合。UQCRC1 在两种方法中都达标，CYC1 和 COX5A 对方法更敏感。逐一剔除样本（leave-one-out）后，呼吸链面板的方向保持一致。方向稳定仍然无法排除混杂。

```bash
python -m unittest discover -s tests -v
Rscript --vanilla validation/crosscheck.R
python scripts/render_notebook.py
```

第一个命令检查统计计算、FastAPI 和模拟的模型响应。第二个命令需要 R，沿用同一份探针映射后重新计算系数与多重校正。第三个命令执行 Notebook 的 Python 单元并更新图表。每次修改代码后都要重新检查结果。

## 7　演示接口与文献证据

运行 `python -m uvicorn aging.api:app --host 127.0.0.1 --port 8000`，在浏览器打开 [Swagger UI](http://127.0.0.1:8000/docs)。选择 POST /v1/genes，点击 Try it out，输入下面的 JSON 后执行。

```json
{"genes":["CDKN1A","UQCRC1","GLB1"],"fdr":0.05}
```

预期 CDKN1A 为正、UQCRC1 为负、GLB1 在 missing 数组中。对照 `results/markers.csv` 的相应行。再运行 `python -m aging.literature CDKN1A` 查看提交给模型前的材料，包含基因效应和文献摘要笔记。只有显式启用 --live 才会请求 OpenAI。详见 [API 说明](API.md)。不应把模拟响应说成真实模型验证。

## 8　如何用英文讲清楚

> I compared gene expression in resting skeletal muscle from 15 younger and 21 older adults. After adjusting for sex, the respiratory-chain panel showed lower expression in the older group. I checked how sensitive the results were to individual donors and to the choice of standard errors. The main limitation is that bulk RNA cannot distinguish changes in cell composition from changes within a cell type.

进一步讨论时，可以解释为什么采用同一组织、如何去除多重映射探针、为什么两种误差模型得到不同数量的基因，以及后续如何用独立队列和单核转录组（single-nucleus RNA sequencing）检验细胞组成的影响。不要声称已经验证了抗衰老药物、建立年龄预测模型或完成外部临床验证。
