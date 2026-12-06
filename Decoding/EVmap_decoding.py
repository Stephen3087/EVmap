## 20231130 lyc

import gzip
import argparse
import json

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
try:
    import editdistance
except ImportError:  # lightweight fallback so the pipeline also runs without the C package
    class _EditDistanceFallback:
        @staticmethod
        def eval(a, b):
            previous = list(range(len(b) + 1))
            for i, ca in enumerate(a, 1):
                current = [i]
                for j, cb in enumerate(b, 1):
                    current.append(min(previous[j] + 1,
                                       current[j - 1] + 1,
                                       previous[j - 1] + (ca != cb)))
                previous = current
            return previous[-1]
    editdistance = _EditDistanceFallback()


def plot_heatmap(input_file, readline_number, z_name, ab_name, save_file, x, y, z, ab, vmin,json_file,show_blank_spots):
    seqline = extract_seq_line(input_file)
    n_line = len(seqline)
    print(f">>> Read {n_line} lines")
    #
    print(f">>> Reading barcodes...")
    df = seqline2df(seqline, sample_lines=readline_number)

    print(f">>> Checking recall_rate...")
    rr = check_recall_rate(df, z_barcode_list=z[z_name], ab_barcode_list=ab[ab_name], x_coord=x, y_coord=y)
    print(f">>> Recall rate: {rr}")

    print(f">>> UMI mapping...")
    count, dup = df_count(df, z_barcode_list=z[z_name], ab_barcode_list=ab[ab_name], x_coord=x, y_coord=y)
    print(f">>> Duplication rate: {dup}")

    draw(count, x_coord=x, y_coord=y, save_path=save_file, title=ab_name, vmin=vmin,json_file=json_file, show_blank_spots=show_blank_spots)


def create_barcode(xyfile, custom_ab, custom_z, fuzzy):
    space_barcode = pd.read_csv(xyfile, sep='\t')
    x_coord = {}
    y_coord = {}
    for i in range(50):
        x_coord[space_barcode.values[i, 0].strip()] = i
        y_coord[space_barcode.values[i, 1].strip()] = i

    z_barcode_dic = {'z_1': 'TAGTGCAA', 'z_2': 'GCTACAAA', 'z_3': 'AATCCGTA', 'z_4': 'ACTGGTGA', 'z_5': 'TGTCACCA',
                     'z_6': 'CGGTTACA', 'z_7': 'GTCTAGAC', 'z_8': 'TGAACTAC', 'z_9': 'CTAGTCGC', 'z_10':'ATCGAACA',
                     'z_11':'CCGATGTC', 'z_12':'GAACATGA', 'z_13':'ACCAACAA', 'z_14':'AGAGCCAA', 'z_15':'ATTCGCAA',
                     'z_16':'AGGCAGAA', 'z_17':'ACATGGAA', 'z_18':'AAGACACA', 'z_19':'AGACGACA', 'z_20':'AACCTCCA',
                     'z_21':'AGCTCGCA', 'z_22':'ACTATGCA', 'z_23':'ACGTATCA', 'z_24':'AACTGAGA'}
    ab_barcode_dic = {'mAQP2':'ACAGTG','IgG':'CGATGT'}

    if custom_ab != "":
        ab_barcode_dic['new'] = custom_ab
        antibody_barcode = "new"
    if custom_z != "":
        z_barcode_dic['new'] = custom_z
        z_axis_barcode = "new"

    if fuzzy:
        fuzzy_xcoord = create_fuzzy_coord(x_coord)
        fuzzy_ycoord = create_fuzzy_coord(y_coord)
        fuzzy_zbarcode_dic = create_fuzzy_barcode(z_barcode_dic)
        fuzzy_abbarcode_dic = create_fuzzy_barcode(ab_barcode_dic)

        return fuzzy_xcoord, fuzzy_ycoord, fuzzy_zbarcode_dic, fuzzy_abbarcode_dic

    return x_coord, y_coord, z_barcode_dic, ab_barcode_dic


def min_barcode_hm_distance(barcode):
    gmin = 100
    for idx, xb in enumerate(barcode):
        for idx2, xb2 in enumerate(barcode):
            if idx == idx2:
                continue

            min_hd = editdistance.eval(xb, xb2)

            if min_hd < gmin:
                gmin = min_hd

    return gmin


def extract_seq_line(fqfile):
    f = gzip.open(fqfile)
    lines = f.read().split(b'\n')
    seq_lines = [lines[i].decode('utf-8') for i in range(1, len(lines), 4)]

    return seq_lines


def create_fuzzy_coord(space_coord):
    # Same output as exhaustive edit-distance filtering, but enumerate the
    # 1-substitution variants directly (24 variants for an 8-nt barcode).
    fuzzy_spacecoord = {}
    for seq in space_coord.keys():
        coord = space_coord[seq]
        fuzzy_spacecoord[seq] = coord
        for i, base in enumerate(seq):
            for alt in 'ATCG':
                if alt != base:
                    fuzzy_spacecoord[seq[:i] + alt + seq[i + 1:]] = coord
    return fuzzy_spacecoord


def create_fuzzy_barcode(barcode_dic):
    fuzzy_barcode_dic = {}
    for name in barcode_dic.keys():
        seq = barcode_dic[name]
        variants = [seq]
        for i, base in enumerate(seq):
            for alt in 'ATCG':
                if alt != base:
                    variants.append(seq[:i] + alt + seq[i + 1:])
        fuzzy_barcode_dic[name] = variants
    return fuzzy_barcode_dic


def seqline2df(seq_lines, sample_lines=10000):
    structed_num = 0
    unstructed_num = 0
    read_dict = {'ab_barcode': [], 'z_barcode': [], 'x_barcode': [], 'y_barcode': [], 'umi': []}
    timer = 0

    def read_barcode(read_dict, line):
        read_dict['ab_barcode'].append(line[21:27])
        read_dict['z_barcode'].append(line[57:65])
        read_dict['x_barcode'].append(line[95:103])
        read_dict['y_barcode'].append(line[133:141])
        read_dict['umi'].append(line[141:151])

    if sample_lines > 0:

        # fq.seek(0, 0)
        for line in seq_lines:

            timer += 1
            read_barcode(read_dict, line)

            if timer == sample_lines:
                break

    else:

        # fq.seek(0, 0)
        for line in seq_lines:
            timer += 1
            read_barcode(read_dict, line)

    read_df = pd.DataFrame(read_dict)

    return read_df


def check_recall_rate(read_df, z_barcode_list, ab_barcode_list, x_coord, y_coord):
    if isinstance(z_barcode_list, str):
        z_barcode_list = [z_barcode_list]
    if isinstance(ab_barcode_list, str):
        ab_barcode_list = [ab_barcode_list]
    filtered_df = read_df[
        read_df['z_barcode'].isin(z_barcode_list) &
        read_df['ab_barcode'].isin(ab_barcode_list) &
        read_df['x_barcode'].isin(x_coord.keys()) &
        read_df['y_barcode'].isin(y_coord.keys())
        ]

    total = len(read_df)
    correct = len(filtered_df)

    return round(correct / total * 100, 2) if total > 0 else 0.0


def df_count(df, z_barcode_list, ab_barcode_list, x_coord, y_coord):
    df = df.query('z_barcode == @z_barcode_list')
    df = df.query('ab_barcode == @ab_barcode_list')

    pre_dedup_size = df.shape[0]
    df = df[~df.duplicated()]
    post_dedup_size = df.shape[0]
    duplication_rate = ((pre_dedup_size - post_dedup_size) / pre_dedup_size * 100
                        if pre_dedup_size > 0 else 0.0)

    x_coord_list = list(x_coord.keys())
    df = df.query('x_barcode == @x_coord_list')

    y_coord_list = list(y_coord.keys())
    df = df.query('y_barcode == @y_coord_list')

    df_count = df.groupby(['x_barcode', 'y_barcode']).size().reset_index().rename(columns={0: 'count'})

    # print('Duplication rate: {0}'.format(duplication_rate))

    return df_count, duplication_rate


def draw(df_count, x_coord, y_coord,json_file, show_blank_spots, shape='dot', save_path='test.pdf', title='', threshold=0, vmin=-1, out_path='matrix.txt'):
    mat = np.zeros((50, 50))
    for index, row in df_count.iterrows():
        mat[x_coord[row['x_barcode']], y_coord[row['y_barcode']]] += row['count']

    # np.savetxt('matrix.txt', mat, fmt='%d', delimiter='\t')

    umi_per_spots = mat[mat > 1000]
    umi_per_spots = umi_per_spots.mean() if umi_per_spots.size > 0 else 0.0
    # print(f'>>> UMI per spot:{umi_per_spots}')

    # mat[mat<20] = np.NaN
    masked_mat = np.ma.masked_where(mat <= threshold, mat)
    blank_mat = np.ma.masked_where(mat > threshold, mat)

    if shape == 'square':
        plt.matshow(np.log1p(masked_mat), cmap='Greens')
        plt.colorbar(shrink=0.5)

    elif shape == 'dot':
        nx, ny = mat.shape

        out_X, out_Y, out_values = zip(*[(j + 1, i + 1, mat[i, j]) for i in range(nx) for j in range(ny)])
        out_X_blank, out_Y_blank, out_values_blank = zip(
            *[(j + 1, i + 1, blank_mat[i, j]) for i in range(nx) for j in range(ny)])

        X, Y, values = zip(*[(j + 1, i + 1, np.log1p(masked_mat[i, j])) for i in range(nx) for j in range(ny)])
        X_blank, Y_blank, values_blank = zip(
            *[(j + 1, i + 1, np.log1p(blank_mat[i, j])) for i in range(nx) for j in range(ny)])
        if json_file:
            with open(json_file, 'r') as file:
                data = json.load(file)
            spots = data['spots']
            values = list(values)
            for i in range(2500):
                tissue = spots[i]['tissue']
                if tissue == 'False':
                    values[i] = np.ma.masked
                    row = spots[i]['row']
                    col = spots[i]['col']
                    mat[row-1, col-1] = 0
            values = tuple(values)

            out_values = list(out_values)
            for i in range(2500):
                tissue = spots[i]['tissue']
                if tissue == 'False':
                    out_values[i] = np.ma.masked
                    mat[spots[i]['row']-1, spots[i]['col']-1] = 0
            out_values = tuple(out_values)

            out_data = np.zeros((nx, ny), dtype=float)
            for i, spot in enumerate(spots):
                row, col = spot['row'], spot['col']
                if spot['tissue'] == 'False':
                    out_data[row - 1, col - 1] = 0
                else:
                    out_data[row - 1, col - 1] = out_values[i]
        else:
            # No tissue-selection JSON: keep all 50 x 50 spots.
            out_data = mat

        np.savetxt(out_path, out_data, fmt='%.6f', delimiter='\t', comments='')


        cmap = plt.cm.jet
        cmap.set_bad("white")

        fig, ax = plt.subplots(figsize=(6, 5))
        ax.set_aspect('equal')

        ax.set_facecolor('white')
        if show_blank_spots == 'False':
            color = 'white'
        else: 
            color = 'lightgrey'
        ax.scatter(x=X_blank, y=Y_blank, s=10, c=color, alpha=1)
        if vmin == -1:
            sc = ax.scatter(x=X, y=Y, s=10, c=values, cmap=cmap, alpha=1)
        else:
            sc = ax.scatter(x=X, y=Y, s=10, c=values, cmap=cmap, alpha=1, vmin=vmin)
        cbar = fig.colorbar(sc, shrink=0.5)
        cbar.ax.set_ylabel('log1p(UMI count)')
        ax.set_xlabel('X')
        ax.set_ylabel('Y')
        ax.set_title('{0}'.format(title))
        plt.savefig(save_path)
        plt.close(fig)


def main():
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("-in", "--input_file", type=str, help="input fastq file")
    common.add_argument("-ab", "--antibody_barcode", type=str, help="antibody barcode name")
    common.add_argument("-abseq", "--antibody_barcode_sequence", type=str, default="", help="antibody barcode sequence")
    common.add_argument("-z", "--z_axis_barcode", type=str, help="z axis barcode name")
    common.add_argument("-zseq", "--z_axis_sequence", type=str, default="", help="z axis barcode sequence")
    common.add_argument("-xy", "--xy_barcode_file", type=str,
                        help="path to tab delimited file containing information about spatial xy barcode")
    common.add_argument("-f", "--fuzzy_mode", action="store_true", help="activate fuzzy mode")
    common.add_argument("-e", "--maximum_error_base", type=int, default=1, help="number of base errors allowed")
    common.add_argument("-l", "--readline_number", type=int, default=0,
                        help="number of lines read into dataframe, 0 means all lines")
    common.add_argument("-vmin", "--scale_bar_min", type=int, default=-1, help="minimum value for scale bar")
    common.add_argument("-json","--json_file",type=str,default="",help="optional tissue-selection JSON generated by DynamicST-Assist; omit to keep all spots")
    common.add_argument("-bs","--show_blank_spots",type=str,default='False',help='Show blank spots or not')

    parser = argparse.ArgumentParser(description="wupipeline for spatial proteomics")
    subparsers = parser.add_subparsers(dest='subcommand', help="subcommand")

    plot_heatmap_parser = subparsers.add_parser("plot_heatmap", help="plot heatmap", parents=[common])
    plot_heatmap_parser.add_argument("-s", "--save_file", type=str, default="test.pdf", help="path for save files")
    plot_heatmap_parser.set_defaults(func=plot_heatmap)

    args = parser.parse_args()
    # input_file = 'SQ24061789-RJ-20240814-FQ-cell-cell_combined_R1.fastq.gz'
    # readline_number = 0
    # z_axis_barcode = 'z_9'
    # antibody_barcode = 'mAQP2'
    # save_file = 'mAQP2-Z9.pdf'
    # xy_barcode_file = 'XY_barcode.txt'
    # scale_bar_min = -1
    # antibody_barcode_sequence = ''
    # z_axis_sequence = ''
    # fuzzy_mode = "store_true"

    # if args.subcommand == 'plot_heatmap':
    x_coord, y_coord, z_barcode_dic, ab_barcode_dic = create_barcode(xyfile=args.xy_barcode_file,
                                                                         custom_ab=args.antibody_barcode_sequence,
                                                                         custom_z=args.z_axis_sequence,
                                                                         fuzzy=args.fuzzy_mode)
    z_name = "new" if args.z_axis_sequence else args.z_axis_barcode
    ab_name = "new" if args.antibody_barcode_sequence else args.antibody_barcode
    plot_heatmap(input_file=args.input_file, readline_number=args.readline_number, z_name=z_name,
                     ab_name=ab_name, save_file=args.save_file, x=x_coord, y=y_coord, z=z_barcode_dic,
                     ab=ab_barcode_dic, vmin=args.scale_bar_min,json_file=args.json_file,show_blank_spots=args.show_blank_spots)
    # else:
    #     parser.print_help()


if __name__ == '__main__':
    main()