from Bio import SeqIO
import random
import protlearn.features as pf
import protlearn.preprocessing
import numpy as np
from sklearn.model_selection import train_test_split
from sklearn.svm import LinearSVC
from sklearn.metrics import classification_report, confusion_matrix, accuracy_score
from sklearn.metrics import RocCurveDisplay
import matplotlib.pyplot as plt

def generate_features(sample):
    length = pf.length(sample)/35000
    if len(sample) == 1:
        length = np.expand_dims(length, 0)
    aac = pf.aac(sample)[0]
    ngram = pf.ngram(sample)[0]
    return np.concatenate((length, aac, ngram), axis=1)
    #aaindex1 = pf.aaindex1(sample, standardize="zscore")[0]
    #return np.concatenate((length, aac, ngram, aaindex1), axis=1)

def convert():
    fasta_sequences_CATAL = SeqIO.to_dict(SeqIO.parse(open("./bio_data/uniprotkb_WITH_catal.fasta"),'fasta'))
    fasta_sequences_ALL = SeqIO.to_dict(SeqIO.parse(open("./bio_data/uniprotkb_ALL.fasta"),'fasta'))

    seq_all = set(fasta_sequences_ALL.keys())
    seq_catal = set(fasta_sequences_CATAL.keys())

    seq_NOCATAL = seq_all.difference(seq_catal)

    fasta_dict_NOCATAL = {}
    for i in seq_NOCATAL:
        fasta_dict_NOCATAL[i] = fasta_sequences_ALL[i]


    with open('./bio_data/uniprotkb_NOCATAL.fasta', 'w') as f:
        SeqIO.write(fasta_dict_NOCATAL.values(), f, 'fasta')


def run():
    fasta_sequences_CATAL = SeqIO.to_dict(SeqIO.parse(open("./bio_data/uniprotkb_WITH_catal.fasta"),'fasta'))
    fasta_sequences_NOCATAL = SeqIO.to_dict(SeqIO.parse(open("./bio_data/uniprotkb_NOCATAL.fasta"),'fasta'))

    catal_sample = [str(fasta_sequences_CATAL[i].seq) for i in fasta_sequences_CATAL]
    nocatal_sample = [str(fasta_sequences_NOCATAL[i].seq) for i in fasta_sequences_NOCATAL]
    nocatal_sample = random.sample(nocatal_sample, len(catal_sample))

    catal_sample_natural = protlearn.preprocessing.remove_unnatural(catal_sample)
    nocatal_sample_natural = protlearn.preprocessing.remove_unnatural(nocatal_sample)

    catal_features = generate_features(catal_sample_natural)
    nocatal_features = generate_features(nocatal_sample_natural)

    X = np.concatenate((catal_features, nocatal_features))
    y = np.concatenate((np.ones(len(catal_features)), np.zeros(len(nocatal_features))))

    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.95, random_state=101)

    print("Training...")
    model = LinearSVC(verbose=1)
    model.fit(X_train, y_train)
    print("Predicting...")
    y_pred = model.predict(X_test)

    print(confusion_matrix(y_test, y_pred))
    print(classification_report(y_test, y_pred))
    print("Accuracy Score:", accuracy_score(y_test, y_pred))

    RocCurveDisplay.from_estimator(model, X_test, y_test)
    plt.show()

run()





    
  









        
