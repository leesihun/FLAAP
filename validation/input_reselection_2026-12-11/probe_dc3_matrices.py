"""Check whether the archived Nastran matrices match this physical deck before using them as a reference."""
from pathlib import Path
import sys,json
import numpy as np
import h5py
from scipy.sparse import csc_matrix,diags
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT))
from flaap.io.nastran_fe import fe_modal_model
BASE=Path(__file__).resolve().parent
_,fe=fe_modal_model(str(BASE/'derived/DC3_M3_structure.bdf'),nmodes=8,rigid=True,unsupported='error')
p=BASE/'sources/dc3_loadskernel/doc/tutorials/DC3_model/fem/SOL103_M3.mtx.h5'
records=[];matrices={}
with h5py.File(p)as f:
    g=f['NASTRAN/RESULT/MATRIX/GENERAL']
    for row in g['IDENTITY'][:]:
        name=row['NAME'].decode();nr,nc=int(row['ROW']),int(row['COLUMN']);nnz=int(row['NON_ZERO'])
        cp,dp=int(row['COLUMN_POS']),int(row['DATA_POS'])
        indptr=np.r_[g['COLUMN'][cp:cp+nc]['POSITION']-dp,nnz]
        # Column positions are absolute offsets in the shared DATA dataset.
        data=g['DATA'][dp:dp+nnz]
        mat=csc_matrix((data['VALUE'],data['ROW'],indptr),shape=(nr,nc))
        rec={'name':name,'shape':[nr,nc],'form':int(row['FORM'])}
        if name=='GM':
            dependent=np.setdiff1d(np.arange(fe.K.shape[0]),fe.ind_dofs)
            target=fe.T[dependent,:]
            rec['flaap_shape']=list(target.shape)
            if target.shape==mat.shape:
                rec['relative_frobenius_difference']=float(np.linalg.norm((mat-target).toarray())/np.linalg.norm(mat.toarray()))
                rec['max_abs_difference']=float(abs(mat-target).max())
            rec['qualification']='Partitions from FLAAP independent DOFs; ordering not decoded independently from USET.'
            records.append(rec);continue
        if name not in ('KGG','MGG'):records.append(rec);continue
        target=fe.K if name=='KGG'else fe.M
        rec['flaap_shape']=list(target.shape)
        rec['node_count']=len(fe.node_ids);rec['ids_sorted']=bool(np.all(np.diff(fe.node_ids)>0))
        if target.shape==mat.shape:
            rec['stored_asymmetry']=float(abs(mat-mat.T).max())
            coo=mat.tocoo();rec['stored_lower']=int(np.sum(coo.row>coo.col));rec['stored_upper']=int(np.sum(coo.row<coo.col))
            # HDF5 can contain both halves even when FORM 6 declares symmetry.
            if not rec['stored_lower'] or not rec['stored_upper']:
                mat=mat+mat.T-diags(mat.diagonal())
            rec['relative_frobenius_difference']=float(np.linalg.norm((mat-target).toarray())/np.linalg.norm(mat.toarray()))
            rec['max_abs_difference']=float(abs(mat-target).max())
            rec['qualification']='Assumes Nastran g-set order is ascending GRID ID / component; not yet independently verified from USET.'
            matrices[name]=mat
        records.append(rec)
(BASE/'dc3_matrix_probe.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
print(json.dumps(records,indent=2))
