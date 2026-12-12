#!/usr/bin/env python
# 
import os, sys, re, json, copy, glob, pprint, shutil
import numpy as np
from collections import OrderedDict
from astropy.table import Table
from tqdm import tqdm

#input_lib_file = 'FSPS_CSP_tau_SFH_various_ages_apply_EBV/outputs/lib.FSPS.CSP.tau.varying.Padova.BaSeL.Z0.0190.EBV.SED'
#output_lib_file = 'FSPS_CSP_tau_SFH_various_ages_apply_EBV/outputs/lib.FSPS.CSP.tau.varying.Padova.BaSeL.Z0.0190.EBV.SED.fits'
#input_lib_file = 'BC03_Constant_SFH_at_multiple_ages/lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED'
#output_lib_file = 'BC03_Constant_SFH_at_multiple_ages/lib.BC03.Padova1994.BaSeL.Z0.0190.ConstSFH.MultiAge.EBV.SED.fits'

#input_lib_file = 'DL07_2014_updates_FIR/lib.DL07.2010.03.18.spec.2.0.with.LFIR.40.122.HiExCom.SED'
#output_lib_file = 'DL07_2014_updates_FIR/lib.DL07.2010.03.18.spec.2.0.with.LFIR.40.122.HiExCom.SED.fits'
input_lib_file = 'DL07_2014_updates_FIR/lib.DL07.2010.03.18.spec.2.0.with.LFIR.40.122.LoExCom.SED'
output_lib_file = 'DL07_2014_updates_FIR/lib.DL07.2010.03.18.spec.2.0.with.LFIR.40.122.LoExCom.SED.fits'

def lib_file_get_header(Lib_file):
    # return the 'NVAR1' value and 
    # return the number of '#' commented lines at the beginning of the Lib_file.
    Lib_header = {}
    NLINE = 0
    NBYTE = 0
    with open(Lib_file,'r') as fp:
        last2_valid_header_line = ''
        last1_valid_header_line = ''
        first_valid_data_line = ''
        while True:
            data_line = fp.readline()
            if not data_line:
                break
            if data_line.startswith('#'):
                NLINE = NLINE + 1
                #NBYTE = fp.tell() # the last +1 accounts for the ending 
                if data_line.strip() != '#':
                    for header_key in ['NVAR1', 'NVAR2', \
                                       'NPAR', \
                                       'NPAR1', 'NPAR2', 'NPAR3', 'NPAR4', 'NPAR5', 'NPAR6', 'NPAR7', 'NPAR8', 'NPAR9', 'NPAR10', 'NPAR11', 'NPAR12', 'NPAR13', 'NPAR14', 'NPAR15', 'NPAR16', 'NPAR17', 'NPAR18', 'NPAR19', 'NPAR20', \
                                       'CPAR1', 'CPAR2', 'CPAR3', 'CPAR4', 'CPAR5', 'CPAR6', 'CPAR7', 'CPAR8', 'CPAR9', 'CPAR10', 'CPAR11', 'CPAR12', 'CPAR13', 'CPAR14', 'CPAR15', 'CPAR16', 'CPAR17', 'CPAR18', 'CPAR19', 'CPAR20', \
                                       'TPAR1', 'TPAR2', 'TPAR3', 'TPAR4', 'TPAR5', 'TPAR6', 'TPAR7', 'TPAR8', 'TPAR9', 'TPAR10', 'TPAR11', 'TPAR12', 'TPAR13', 'TPAR14', 'TPAR15', 'TPAR16', 'TPAR17', 'TPAR18', 'TPAR19', 'TPAR20', ]:
                        #<TODO># max 20 pars allowed.
                        #if data_line.startswith('# %s'%(header_key)):
                        if re.match(r'^#\s*%s\s*=.*'%(header_key), data_line):
                            data_line_split = data_line.split('=')
                            if len(data_line_split) >= 2:
                                data_line_split = data_line_split[1]
                                if data_line_split.find('#') > 0:
                                    data_line_split = data_line_split.split('#')[0]
                                if header_key.startswith('N') or header_key.startswith('C'):
                                    Lib_header[header_key] = int(data_line_split)
                                else:
                                    Lib_header[header_key] = data_line_split.strip()
                    last2_valid_header_line = last1_valid_header_line
                    last1_valid_header_line = data_line
            elif data_line.strip() == '':
                continue
            else:
                first_valid_data_line = data_line
                NBYTE = fp.tell() - len(data_line)
                break
        fp.close()
    Lib_header['NLINE'] = NLINE
    Lib_header['NBYTE'] = NBYTE
    # 
    if last2_valid_header_line == '':
        raise Exception('Error! Failed to read header column names from "%s"!'%(Lib_file))
    else:
        Lib_header['colnames'] = last2_valid_header_line.replace('#','').strip().split()
    # 
    if last1_valid_header_line == '':
        raise Exception('Error! Failed to read header column names from "%s"!'%(Lib_file))
    else:
        Lib_header['colunits'] = last1_valid_header_line.replace('#','').strip().split()
    # 
    if len(Lib_header['colnames']) != Lib_header['NPAR'] + 2:
        raise Exception('Error! The column number and header NPAR do not match in "%s"!'%(Lib_file))
    # 
    if first_valid_data_line == '':
        raise Exception('Error! Failed to read a first data line from "%s"!'%(Lib_file))
    else:
        data_array = first_valid_data_line.strip().split()
        Lib_header['coltypes'] = []
        for i,data_str in enumerate(data_array):
            if re.match(r'^[0-9eE.+-]+$', data_str):
                Lib_header['coltypes'].append(np.float64)
                #Lib_header['coltypes'].append( (Lib_header['colnames'][i], float) )
            else:
                Lib_header['coltypes'].append(str) # np.str is a deprecated alias for the builtin `str`.
                #Lib_header['coltypes'].append( (Lib_header['colnames'][i], str) )
    # 
    return Lib_header


def lib_file_get_data_block(Lib_file, starting_data_line_index, Lib_header = [], verbose = True):
    # starting_data_line_index starts from 0 in the pure data block, i.e., no commented lines accounted. 
    # e.g., starting_data_line_index = 0, means the first LVG template in the LVG library file. 
    if Lib_header == []: Lib_header = lib_file_get_header(Lib_file)
    Lib_begin = Lib_header['NLINE'] + starting_data_line_index                         # the line number index (starting from 0) in the Lib_file, which defines the data block of one LVG template.
    Lib_end   = Lib_header['NLINE'] + starting_data_line_index + Lib_header['NVAR1']-1 # the line number index (starting from 0) in the Lib_file, which defines the data block of one LVG template.
    if verbose:
        print('Lib_begin %s'%(Lib_begin+1))
        print('Lib_end %s'%(Lib_end+1))
    # 
    #if verbose: print('np.genfromtxt(Lib_file, skip_header=%d, max_rows=%d)'%(Lib_begin, Lib_header['NVAR1']))
    #Lib_arr = np.genfromtxt(Lib_file, skip_header=Lib_begin, max_rows=Lib_header['NVAR1']) #<20200416># text will be lost as default dtype is float
    # 
    Lib_content = []
    with open(Lib_file, 'r') as fp:
        lines_to_skip = Lib_begin
        while lines_to_skip > 0:
            fp.readline()
            lines_to_skip -= 1
        lines_to_read = Lib_header['NVAR1']
        while lines_to_read > 0:
            Lib_content.append(tuple(fp.readline().strip().split()))
            lines_to_read -= 1
    # 
    Lib_arr = np.array(Lib_content)
    arr_dtypes = [('X','f8'), ('Y','f8')]
    for k in range(Lib_header['NPAR']):
        try:
            Lib_arr[0,k+2].astype(float)
            arr_dtypes.append(('PAR%d'%(k+1), 'f8'))
        except:
            max_len = np.max([len(t) for t in Lib_arr[:,k+2]])
            #arr_dtypes.append(('PAR%d'%(k+1), 'U%d'%(max_len+1)))
            arr_dtypes.append(('PAR%d'%(k+1), 'object'))
    # 
    Lib_arr = np.array(Lib_content, dtype=arr_dtypes)
    #print(Lib_arr.shape)
    #print(Lib_arr.dtype)
    # 
    return Lib_arr



header = lib_file_get_header(input_lib_file)
print('header:')
pprint.pprint(header)


with open(input_lib_file, 'r') as fp:
    for i in range(header['NLINE']):
        fp.readline()
    data = OrderedDict()
    meta = OrderedDict()
    dtypes = OrderedDict()
    ncols = 2+header['NPAR']
    nrows = header['NVAR2'] * header['NVAR1']
    #meta['X'] = 'Num: {}, Name: {!r}, Unit: {!r}'.format(header['NVAR1'], header['colnames'][0], header['colunits'][0])
    #meta['Y'] = 'Num: {}, Name: {!r}, Unit: {!r}'.format(header['NVAR1'], header['colnames'][1], header['colunits'][1])
    meta['NVAR'] = 2
    meta['NVAR1'] = header['NVAR1']
    meta['NVAR2'] = header['NVAR2']
    meta['TVAR1'] = 'X'
    meta['TVAR2'] = 'Y'
    meta['SVAR1'] = header['colnames'][0]
    meta['SVAR2'] = header['colnames'][1]
    meta['NPAR'] = header['NPAR']
    for i in range(len(header['colnames'])):
        name = header['colnames'][i]
        dtype = header['coltypes'][i]
        if i >= 2:
            meta[f'NPAR{i-1}'] = header[f'NPAR{i-1}']
            meta[f'TPAR{i-1}'] = header[f'TPAR{i-1}']
            meta[f'UPAR{i-1}'] = header['colunits'][i]
            meta[f'SPAR{i-1}'] = header['colnames'][i]
            # 'Num: {}, Name: {!r}, Unit: {!r}, DType: {!r}'.format(
            #     header[f'NPAR{i-1}'], header[f'TPAR{i-1}'], header['colunits'][i], np.dtype(dtype).str)
        data[name] = np.zeros(nrows, dtype=dtype)
    data['datablock'] = np.zeros(nrows, dtype=int)
    # 
    i = 0
    for j in tqdm(range(header['NVAR2'])):
        for k in tqdm(range(header['NVAR1']), leave=False):
            line = fp.readline()
            items = line.split()
            for l in range(ncols):
                dtype = header['coltypes'][l]
                name = header['colnames'][l]
                data[name][i] = dtype(items[l])
                if i == 0:
                    print(f'data[{name!r}]:', data[name])
            data['datablock'][i] = j
            if i == 0:
                print('first data line:')
                print(line)
            i+=1
            #break
        #break
    # 
    table = Table(data)
    table.meta = meta
    if os.path.exists(output_lib_file):
        shutil.move(output_lib_file, output_lib_file+'.backup')
    table.write(output_lib_file, format='fits')
    print('Output to {!r}'.format(output_lib_file))






