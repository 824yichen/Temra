import os, re
import numpy as np
import pandas as pd
from IPython.display import display
import warnings
warnings.filterwarnings("ignore") 

import scipy.sparse as sparse
from scipy.io import mmread
from scipy.stats import pearsonr, pointbiserialr

import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from matplotlib.lines import Line2D
from sklearn.cluster import KMeans
from multiprocessing import Pool
import pickle
# import scanpy as sc

import Orange

###data load#########################################################################
data = Orange.data.Table("data")
target_column_name = "reponse" 
target_column = data.domain[target_column_name]
new_domain = Orange.data.Domain(
    attributes=[attr for attr in data.domain.attributes if attr != target_column],
    class_vars=target_column
)
new_data = data.transform(new_domain)

###preprocess########################################################################
flags = sum([Orange.preprocess.Remove.SortValues, Orange.preprocess.Remove.RemoveConstant, Orange.preprocess.Remove.RemoveUnusedValues])
remover = Orange.preprocess.Remove(attr_flags=flags, class_flags=flags)
new_data1 = remover(new_data)
attr_results, class_results = remover.attr_results, remover.class_results
normalizer = Orange.preprocess.Normalize(norm_type=Orange.preprocess.Normalize.NormalizeBySpan)
normalized_data = normalizer(new_data1)

###feature.selection#################################################################
gain = Orange.preprocess.score.InfoGain() ###Multi_methods
scores = gain(normalized_data)
print(scores)

anova = Orange.preprocess.score.Chi2() ###Multi_methods
selector = Orange.preprocess.SelectBestFeatures(method=anova, k=20) ###k selection: all, 200, 100, 50, 20, 10, 5
data2 = selector(normalized_data)

###training##########################################################################

learners = [Orange.classification.TreeLearner(), Orange.classification.SVMLearner(), Orange.classification.NaiveBayesLearner(),
            Orange.classification.KNNLearner(),Orange.classification.RandomForestLearner(), Orange.classification.LogisticRegressionLearner()]
target_class = 'NR'
classifier = learners(data2)
probabilities = classifier(data2, target_class)

###evaluation#######################################################################

res = Orange.evaluation.CrossValidation(data2, learners)
auc = Orange.evaluation.AUC(res)
ca = Orange.evaluation.CA(res)
f1 = Orange.evaluation.F1(res)
print(auc, ca, f1)

###validation#######################################################################
test = Orange.data.Table('Val')###保证训练集与测试集数据分布一致
normalized_test = normalizer(test)
test2 = selector(test)

test_probabilities = classifier(test2)

val_res = Orange.evaluation.testing.TestOnTestData(test2,learners=learner)

###save.model#######################################################################
save_path = "model.pkl"
with open(save_path, 'wb') as f:
    pickle.dump(classifier, f)

print(f"模型已成功保存至 {save_path}")