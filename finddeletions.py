# Part of pipeline to detect Mitochondrial DNA deletions
# Input files required: '_chrM.isoseqrealigned.delreplaced.6columns.tsv'
# Output files produced: 1) tsv of all deletions found 2) tsv of recurring deletions 3) tsv of outlier deletions
# Author: Tanaya Jadhav

import sys
import pandas as pd
import re
import matplotlib.pyplot as plt
import numpy as np
from sklearn import metrics
from sklearn.cluster import DBSCAN

# import pysam

def main(sampleID, tsvfile, outdir, mindellength):
    pd.set_option('display.max_columns', None)
    # datadir = '/mnt/isilon/rajagopalan_lab/projects/Mito/data/' + sampleID + '/'
    headercols = ['readname', 'flag', 'refname', 'pos', 'mapq', 'cigar']
    df = pd.read_csv(tsvfile, sep='\t', header=None, names=headercols, index_col=None)
    rowslist = []
    breakcheck = False
    for i, r in df.iterrows():
        # print(r['readname'])
        # if r['readname'] == 'm64478e_240331_133500/141624638/ccs':
        #     print(r['readname'])
        cigar = r['cigar']
        cigsplit = re.split('(\d+)', cigar)
        if 'D' in cigsplit:
            # print(cigsplit)
            start = r['pos']
            for itr in range(len(cigsplit)):
                if (cigsplit[itr] == 'D') and (15000 >= int(cigsplit[itr-1]) >= mindellength):
                    # print(cigsplit[itr - 1])
                    rowsdict = {}
                    rowsdict['readname'] = r['readname']
                    rowsdict['readpos'] = r['pos']
                    rowsdict['deletion_size'] = int(cigsplit[itr - 1])
                    rowsdict['deletion_start'] = start
                    rowsdict['deletion_end'] = start + int(cigsplit[itr - 1])
                    # rowsdict['cigsplit'] = cigsplit
                    rowslist.append(rowsdict)
                    # print(rowsdict)
                if cigsplit[itr].isalpha() or cigsplit[itr] == '=':
                    if (cigsplit[itr] == '=') or (cigsplit[itr] == 'X') or (cigsplit[itr] == 'D'):
                        start = start + int(cigsplit[itr - 1])
        if breakcheck:
            break
    if len(rowslist) >= 1:
        outdf = pd.DataFrame(rowslist)
        outdf = outdf.sort_values(by=['deletion_size'])
        dloop1_s = 1
        dloop1_e = 576
        dloop2_s = 16024
        dloop2_e = 16569
        # outdf.to_csv(outdir + sampleID + "temp.tsv", sep='\t')
        # outdf = outdf[(dloop1_e < outdf['deletion_start']) & (outdf['deletion_start'] < dloop2_s) &
        #             (dloop1_e < outdf['deletion_end']) & (outdf['deletion_end'] < dloop2_s)]
        if len(outdf) > 0:
            # print(outdf.head(5))
            outdf.to_csv(outdir + sampleID + '_chrM.deletionsfound.tsv', sep='\t', index=False)
            clustering(outdf, sampleID, outdir)
        else:
            with open(outdir + sampleID + '_chrM.deletionsfound.tsv', 'w') as o:
                o.write(sampleID + ": No deletions >= " + str(mindellength) + "bp & outside D-loop found")
    else:
        with open(outdir + sampleID + '_chrM.deletionsfound.tsv', 'w') as o:
            o.write(sampleID + ": No deletions >= " + str(mindellength) + "bp & outside D-loop found")


def clustering(deldf, sample, outdir):
    X = deldf[['deletion_start', 'deletion_end']]
    deldf_counts = X.value_counts().to_frame('counts').reset_index()
    # print(deldf_counts)
    # plt.scatter(deldf['deletion_start'], deldf['deletion_end'])
    # plt.show()
    db = DBSCAN(eps=15, min_samples=2).fit(X)
    labels = db.labels_

    # Number of clusters in labels, ignoring noise if present.
    n_clusters_ = len(set(labels)) - (1 if -1 in labels else 0)
    n_noise_ = list(labels).count(-1)
    unique_labels = set(labels)

    ## plotting:
    # colors = [plt.cm.Spectral(each) for each in np.linspace(0, 1, len(unique_labels))]
    # for k, col in zip(unique_labels, colors):
    #     if k == -1:
    #         col = [0, 0, 0, 1]  # Black color for noise points (label=-1)
    #     class_member_mask = (labels == k)
    #     xy = X[class_member_mask]
    #     print(xy)
    #     plt.scatter(xy['deletion_start'], xy['deletion_end'], s=50, c=[col], marker='o', alpha=0.5)
    #
    # plt.title('DBSCAN Clustering')
    # plt.show()

    # print(n_clusters_, 'clusters')
    # print(n_noise_, 'noise')
    # print(unique_labels, 'labels')
    rowslist = []
    for i in unique_labels:
        if i != -1:
            rowsdict = {}
            cluster_df = X[db.labels_ ==i]
            # print(cluster_df)
            # print(cluster_df.shape)
            rowsdict['deletion_start'] = cluster_df['deletion_start'].median()
            rowsdict['deletion_end'] = cluster_df['deletion_end'].median()
            rowsdict['num_deletions_in_cluster'] = cluster_df.shape[0]
            rowslist.append(rowsdict)
        elif i == -1:
            outlier_df = X[db.labels_ == i]
            # print(outlier_df)
            outlier_df['deletion_size'] = outlier_df['deletion_end'] - outlier_df['deletion_start']
            outlier_df.to_csv(outdir + sample+'.unique_outlier_deletions.tsv', sep='\t', index=False)
    if len(rowslist) >= 1:
        outdf = pd.DataFrame(rowslist)
        outdf = outdf.sort_values(by=['deletion_start'])
        outdf.to_csv(outdir + sample+'.recurring_clustered_deletions.tsv', sep='\t', index=False)

    ## only needed for plotting clusters
    # core_samples_mask = np.zeros_like(labels, dtype=bool)
    # core_samples_mask[db.core_sample_indices_] = True
    #
    # colors = [plt.cm.Spectral(each) for each in np.linspace(0, 1, len(unique_labels))]
    # for k, col in zip(unique_labels, colors):
    #     if k == -1:
    #         # Black used for noise.
    #         col = [0, 0, 0, 1]
    #
    #     class_member_mask = labels == k
    #
    #     xy = X[class_member_mask & core_samples_mask]
    #     # print(xy.columns.tolist())
    #     plt.plot(
    #         xy['deletion_start'],
    #         xy['deletion_end'],
    #         "o",
    #         markerfacecolor=tuple(col),
    #         markeredgecolor="k",
    #         markersize=14,
    #     )
    #
    #     xy = X[class_member_mask & ~core_samples_mask]
    #     # print(xy)
    #     plt.plot(
    #         xy['deletion_start'],
    #         xy['deletion_end'],
    #         "o",
    #         markerfacecolor=tuple(col),
    #         markeredgecolor="k",
    #         markersize=6,
    #     )
    #
    # plt.title(f"Estimated number of clusters: {n_clusters_}")
    # plt.show()


if __name__ == '__main__':
    mindellength = 500
    sampleID = sys.argv[1]
    tsvfile = sys.argv[2]
    outdir = sys.argv[3]
    main(sampleID, tsvfile, outdir)
