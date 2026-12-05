import pandas as pd
import numpy as np
from tensorflow.keras.models import load_model
#from tqdm import tqdm

ex_batchinput = 'ACGCAGTACGATCGCACGCCCCATGAGAACGATAGGTAAACCTGGTGTCCTGTGAGCGACAAAAGCTTAAATGGGAAATACGCGGCCATAAGTCGGTGCGAATACGGGTCGTAGCAATGTTGGTCTGACTATGATCTACATATTACAGGCGGTACGTCTGCTCTGGTCAGCCTCTAATGGCTCGTAAGATAGTGCAGCCGCTGGTGATCACTCGATGACCTCGGCTCCCCATTGCTACTACGGCGATTCTTGGAGAGCCAGCTGCGTTCGCTAATGTGAGGACAGTGTAGTATTAGCAAACGATAAGTCCCCAACTGGTTGTGGCCTATCGAAAAGTGAACTTCATAACACATGCTGTCCCACGCACATGGATGATTTGGACAAATTTGATTCGAGTCTGATCAACCTTCACACAGATCTAGAATCGAAAGCAGTGATCTCCCGGGTGCGAAATAAAAATACTAGGTAACTAGAGGGTCTGCGACGTTCTAAACGTTGGTCCGTCTGAACCGCCATCCAGGATCACGTCGCCCTGAAAAAAAGATATCAGGAACTCTCCTCCTCAGCAGTCTGGTCTATGGAAACTACAGGACTAACCTTCCTGGCAACCGGGGGCTGGGAATCTGTCACATGAGTCAAGGTATTTGCTCGATAATCTATACTCCAGGCATCTAACTTTTCCCACTGCCTTAAGCGGGCCTGCCCTTTCTGCCTGTCGATCCATAGGACTCGTGCCAACGCGCAGGCTTAGTTCGAGGAGAAATATCCGGGGCCAAAGACAACCAGCATCTCGCGTCTTGCCTAACCCCCCTACATGCTGTTATAGAGAATCAGTGGAAACCCGGTGCCAGGCGATGGAATGTCCTTAACTCTGGCAGGAAATTAAAGGGAACGTATATACAACGCAAAGAAGCTGGAAAATTGGCGAGGGAATCCTGTTTCTGTCTATCCAAGAATGGGCATGAGGTGGCAACCGT'
ex_output = 'bin/ex_out.txt'

# CROTON PREDICT ONE STRING

def one_hot_encode(seq, base_map): 
    '''
    One hot encode DNA sequences
    
    Parameters 
    ----------
    seq: str
        sequence to be one hot encoded
    base_map: str where len(bas_map) = 4
        base_map[inx of letter] --> array converted into
        base_map[0] --> [1, 0, 0, 0]
        base_map[1] --> [0, 1, 0, 0]
        base_map[2] --> [0, 0, 1, 0]
        base_map[3] --> [0, 0, 0, 1]
    
    Yield
    -----
    One hot encoded 4 by n array where n = len(seq)
    '''
    seq = seq.upper()
    mapping = dict(zip(base_map, range(4)))
    split_seq = seq.split('N')
    map_seq = [mapping[i] for i in split_seq[0]]
    final_seq = np.eye(4)[map_seq]
    for n in range(len(split_seq) - 1):
        N_arr = np.array([0.25, 0.25, 0.25, 0.25])
        final_seq = np.vstack((final_seq, N_arr))
        map_seq = [mapping[i] for i in split_seq[n + 1]]
        final_seq_ = np.eye(4)[map_seq]
        final_seq = np.vstack((final_seq, final_seq_))
    return final_seq

def croton_predict(input_seq):
    # input_seq is a 60 bp string 
    input_seq = one_hot_encode(input_seq, 'ACGT')
    input_seq = np.reshape(input_seq, (1, 60, 4))
    model = load_model('models/CROTON.h5') #load multitask model
    pred = model.predict(input_seq)
    
    pred_lst = pred.tolist()[0]
    
    return pred_lst

# CROTON BATCH PREDICT
# store predictions in human readeable function in output file

def findall(p, s):
    '''
    Yields
    ------
    All positions of p in the string s
    '''
    i = s.find(p)
    while i != -1:
        yield i
        i = s.find(p, i + 1)

def reverse_complement(seq): # get reverse complement of sequence
    letter_match = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    reverse_complement = "".join(letter_match[b] for b in reversed(seq))
    return reverse_complement

def find_pam_coords(seq):
    '''
    Get pam coords of pams for both + and - versions of a sequence 
    Parameters
    ----------
    seq: string 
        DNA sequence
    # had start and end before, removed for batch pred

    Yields
    ------
    (List of coords of pams on 'seq', List of coords of pams on reverse complement of 'seq')
        - Pam coordinates correspond with the 'N' of 'NGG'
    
    Examples
    --------
    >>> print(find_pam_coords('ACCGCCAGGG', 0, 9))
        Output: ([6, 7], [3, 6]) -->
            seq:                              rc_seq:
            A  C  C  G  C  C  A  G  G  G  //  C  C  C  T  G  G  C  G  G  T
            0  1  2  3  4  5 *6 *7  8  9  //  0  1  2 *3  4  5 *6  7  8  9
    '''
    possible_pams = ['AGG', 'CGG', 'GGG', 'TGG'] # 'NGG' PAMs
    rc_seq = reverse_complement(seq)
    pam_inxs = []
    rc_pam_inxs = [] # reverse complement
    for i in range(len(possible_pams)):
        pam = possible_pams[i]
        pam_inx_lst = [i for i in findall(pam, seq)]
        pam_inxs.extend(pam_inx_lst)
        rc_pam_inx_lst = [i for i in findall(pam, rc_seq)]
        rc_pam_inxs.extend(rc_pam_inx_lst)
    
    coords = [x for x in pam_inxs] 
    rc_coords = [x for x in rc_pam_inxs]
	
    return coords, rc_coords

# fn from positive site, assume, then input seq or rcseq to get results

def batch_pred(ex_batchinput):
    target_60bp = []
    coords, rc_coords = find_pam_coords(ex_batchinput)
	
    coords = [x for x in coords if x - 33 >= 0 and x + 27 <= len(ex_batchinput)][0:3]
    pos_start, pos_end = [x-33 for x in coords], [x+27 for x in coords]
    for i in range(len(coords)):
        target_60bp.append(ex_batchinput[pos_start[i]:pos_end[i]])
    
    rc_coords = [x for x in rc_coords if (x - 33 >= 0) and (x + 27 <= len(ex_batchinput))][0:3]
    neg_start, neg_end = [x-33 for x in rc_coords], [x+27 for x in rc_coords]
    for i in range(len(rc_coords)):
        target_60bp.append(reverse_complement(ex_batchinput)[neg_start[i]:neg_end[i]])
        # target_60bp.append(reverse_complement(ex_batchinput[neg_start[i]:neg_end[i]])) # does not work
        # neg_start, neg_end = [x-27 for x in rc_coords], [x+33 for x in rc_coords] # does not work
    
    df = pd.DataFrame()
    df['strand'] = (len(coords) * ['+']) + (len(rc_coords) * ['-'])
    df['start'] = pos_start + neg_start
    df['end'] = pos_end + neg_end
    df['croton_input'] = target_60bp
    #print(df)
    for i in range(len(df)):
        print(i)
        df['croton_output', i] = croton_predict(target_60bp[i])
    pred_lst = ['del_frq', '1ins', '1del', 'onemod3', 'twomod3', 'frameshift']
    for pred_inx in range(len(pred_lst)):
        print(df.columns[-(pred_inx) - 1])
        df = df.rename({df.columns[0 - pred_inx]: pred_lst[pred_inx]})
    df = df.rename({('croton_output', 0):pred_lst[0]})
    print(df.columns)
    print(df)
    # by stack
batch_pred(ex_batchinput)

# txt file as input