-- Original teaching fixtures. All fingerprints, associations and scores are synthetic.
CREATE TABLE compound (
  cid TEXT PRIMARY KEY, name TEXT NOT NULL, ob_pct REAL NOT NULL,
  dl REAL NOT NULL, fp INTEGER NOT NULL
);
INSERT INTO compound VALUES
 ('C01','槲皮素',48,.28,15), ('C02','山柰酚',39,.23,51),
 ('C03','芒柄花素',30,.18,195), ('C04','教学成分甲',29.9,.25,31),
 ('C05','教学成分乙',45,.17,47), ('C06','木犀草素',42,.24,60),
 ('C07','丹参酮 IIA',46,.32,240), ('C08','甘草查尔酮 A',40,.27,204);
CREATE TABLE herb_compound (
 herb TEXT, cid TEXT REFERENCES compound, PRIMARY KEY(herb,cid)
);
INSERT INTO herb_compound VALUES
 ('黄芪','C01'),('黄芪','C02'),('黄芪','C03'),('黄芪','C04'),('黄芪','C05'),
 ('丹参','C06'),('丹参','C07'),('丹参','C04'),
 ('甘草','C01'),('甘草','C08'),('甘草','C05');
CREATE TABLE reference_ligand (ref TEXT PRIMARY KEY, fp INTEGER NOT NULL);
INSERT INTO reference_ligand VALUES ('R01',15),('R02',55),('R03',199),
 ('R04',62),('R05',241),('R06',205);
CREATE TABLE ref_target (ref TEXT REFERENCES reference_ligand, gene TEXT, PRIMARY KEY(ref,gene));
INSERT INTO ref_target VALUES
 ('R01','AKT1'),('R01','MAPK1'),('R01','PTGS2'),('R02','AKT1'),('R02','TNF'),
 ('R02','IL6'),('R03','PPARG'),('R03','ESR1'),('R04','IL6'),('R04','STAT3'),
 ('R04','MAPK1'),('R05','STAT3'),('R05','VEGFA'),('R06','PTGS2'),('R06','NFKB1');
CREATE TABLE disease_target (disease TEXT, gene TEXT, relevance REAL, PRIMARY KEY(disease,gene));
INSERT INTO disease_target VALUES
 ('type 2 diabetes','AKT1',92),('type 2 diabetes','PPARG',91),('type 2 diabetes','IL6',71),
 ('type 2 diabetes','TNF',68),('type 2 diabetes','MAPK1',56),('type 2 diabetes','INSR',86),
 ('rheumatoid arthritis','TNF',96),('rheumatoid arthritis','IL6',93),
 ('rheumatoid arthritis','PTGS2',82),('rheumatoid arthritis','STAT3',72),
 ('rheumatoid arthritis','NFKB1',67),('rheumatoid arthritis','JAK2',55);
CREATE TABLE ppi (source TEXT, target TEXT, score INTEGER CHECK(score BETWEEN 0 AND 1000),
 PRIMARY KEY(source,target), CHECK(source < target));
INSERT INTO ppi VALUES ('AKT1','MAPK1',930),('AKT1','PPARG',810),('AKT1','TNF',740),
 ('IL6','TNF',960),('IL6','MAPK1',650),('MAPK1','TNF',780),('IL6','STAT3',920),
 ('PTGS2','TNF',840),('IL6','PTGS2',690),('NFKB1','TNF',930),('NFKB1','PTGS2',780),
 ('MAPK1','STAT3',640),('STAT3','VEGFA',710);
-- Each collection has its own annotation background (union of member genes).
CREATE TABLE term (collection TEXT, term_id TEXT PRIMARY KEY, label TEXT);
INSERT INTO term VALUES
 ('GO','DEMO-G1','炎症反应'),('GO','DEMO-G2','对胰岛素的应答'),
 ('GO','DEMO-G3','脂质代谢'),('GO','DEMO-G4','血管生成'),
 ('KEGG','DEMO-K1','TNF 信号通路'),('KEGG','DEMO-K2','胰岛素信号通路'),
 ('KEGG','DEMO-K3','JAK–STAT 信号通路'),('KEGG','DEMO-K4','脂肪酸代谢');
CREATE TABLE annotation (term_id TEXT REFERENCES term, gene TEXT, PRIMARY KEY(term_id,gene));
INSERT INTO annotation VALUES
 ('DEMO-G1','IL6'),('DEMO-G1','TNF'),('DEMO-G1','PTGS2'),('DEMO-G1','NFKB1'),
 ('DEMO-G2','INSR'),('DEMO-G2','AKT1'),('DEMO-G2','MAPK1'),('DEMO-G2','PPARG'),
 ('DEMO-G3','FASN'),('DEMO-G3','ACACA'),('DEMO-G3','PPARG'),('DEMO-G3','SREBF1'),
 ('DEMO-G4','VEGFA'),('DEMO-G4','KDR'),('DEMO-G4','STAT3'),('DEMO-G4','HIF1A'),
 ('DEMO-K1','TNF'),('DEMO-K1','MAPK1'),('DEMO-K1','NFKB1'),('DEMO-K1','PTGS2'),
 ('DEMO-K2','INSR'),('DEMO-K2','AKT1'),('DEMO-K2','MAPK1'),('DEMO-K2','IRS1'),
 ('DEMO-K3','IL6'),('DEMO-K3','STAT3'),('DEMO-K3','JAK2'),('DEMO-K3','SOCS3'),
 ('DEMO-K4','ACADM'),('DEMO-K4','ACADL'),('DEMO-K4','CPT1A'),('DEMO-K4','FASN');
