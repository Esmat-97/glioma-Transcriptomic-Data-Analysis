
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler


df = pd.read_csv("GSE4290_series_matrix.txt", sep="\t", comment="!")
# تعيين العمود النصي كـ index (غالبًا اسمه ID_REF)
df.set_index("ID_REF", inplace=True)
# اختيار الأعمدة الرقمية فقط
numeric_df = df.select_dtypes(include=["number"])




# حساب الانحراف المعياري لكل جين واختيار الأعلى
gene_variance = numeric_df.var(axis=1)



top_genes = numeric_df.loc[gene_variance.sort_values(ascending=False).head(500).index]
# حساب correlation بين الجينات المختارة
corr_genes = top_genes.T.corr()
# رسم heatmap
plt.figure(figsize=(14,10))
sns.heatmap(corr_genes, cmap="coolwarm")
plt.title("Correlation Heatmap of Top 500 Variable Genes")
plt.savefig("Correlation Heatmap of glioblastoma Sample Clustering.png")
plt.show()






# اختيار أعلى 20 جين متغير
top5_genes = gene_variance.sort_values(ascending=False).head(5)
# رسم barplot
plt.figure(figsize=(12,6))
sns.barplot(x=top5_genes.index, y=top5_genes.values, palette="viridis")
plt.xticks(rotation=90)
plt.title("Top 5 Variable Genes")
plt.ylabel("Variance")
plt.xlabel("Gene ID")
plt.savefig("Top 5 Variable Gene.png")
plt.show()




# توحيد البيانات قبل الـ PCA
scaler = StandardScaler()
scaled_data = scaler.fit_transform(top_genes.T)

# تطبيق PCA
pca = PCA(n_components=2)
pca_result = pca.fit_transform(scaled_data)

# رسم العينات في فضاء PCA
plt.figure(figsize=(10,7))
plt.scatter(pca_result[:,0], pca_result[:,1])
plt.title("PCA of Glioblastoma Samples")
plt.xlabel("PC1")
plt.ylabel("PC2")
plt.savefig("PCA_samples.png")
plt.show()




















meta = pd.read_csv(
    "Group_Accession_Title_Source_name_Histopathologica.txt",
    sep="\t",
    encoding="utf-8",
    comment="-",
    skip_blank_lines=True
)

# نخلي الـ GSM IDs هي الـ index
meta = meta.set_index("Group")

# استخراج العمود المطلوب
group_labels = meta["Source name"]
print(group_labels.head())

# توزيع العينات حسب نوع الورم
counts = group_labels.value_counts()
print(counts)


sns.countplot(y=group_labels)
plt.title("Distribution of tumor types")
plt.savefig("Distribution of tumor types.png")
plt.show()


# رسم Pie chart
plt.figure(figsize=(6,6))
plt.pie(
    counts,
    labels=counts.index,
    autopct='%1.1f%%',
    startangle=90
)
plt.title("Distribution ratio of tumor types")
plt.savefig("Distribution ratio of tumor types.png")
plt.show()



















top1_genes = gene_variance.sort_values(ascending=False).head(1)

# نجهز بيانات للتجميع مع الميتاداتا
# نعمل merge بين بيانات الجينات والـ metadata باستخدام الـ index (GSM IDs)
expression_top1 = top_genes.loc[top1_genes.index]  # قيم التعبير لأعلى 20 جين
expression_top1_T = expression_top1.T              # العينات كصفوف

# نضيف العمود الخاص بنوع الورم
expression_top1_T = expression_top1_T.merge(
    meta[["Source name"]],
    left_index=True,
    right_index=True
)

# رسم Boxplot لكل جين عبر المجموعات
plt.figure(figsize=(18,10))
sns.boxplot(
    data=expression_top1_T.melt(id_vars="Source name", var_name="Gene", value_name="Expression"),
    x="Gene", y="Expression", hue="Source name"
)
plt.xticks(rotation=90)
plt.title("Boxplot of Top 20 Variable Genes by Tumor Type")
plt.legend(title="Tumor Type")
plt.tight_layout()
plt.savefig("Boxplot_Top_Gene.png")
plt.show()


# رسم Violin plot لكل جين عبر المجموعات
plt.figure(figsize=(18,10))
sns.violinplot(
    data=expression_top1_T.melt(id_vars="Source name", var_name="Gene", value_name="Expression"),
    x="Gene", y="Expression", hue="Source name", split=True
)
plt.xticks(rotation=90)
plt.title("Violin Plot of Top 20 Variable Genes by Tumor Type")
plt.legend(title="Tumor Type")
plt.tight_layout()
plt.savefig("Violin_Top_Gene.png")
plt.show()





