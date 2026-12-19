import pathlib
import numpy as np
from abaqusConstants import INTEGRATION_POINT, ON
from native_output_identity import ExactContributionLedger, section_identity

class SelectedC3D8RReader:
    def __init__(self,labels,mesh_directory='available_weld_registry'):
        self.labels=labels;self.mesh={};self.counts={}
        for name,chosen in labels.items():
            path=pathlib.Path(mesh_directory)/('mesh_'+name+'.npz')
            with np.load(str(path))as data:
                e=np.array(data['element_labels']);c=np.array(data['connectivity'])
            assert c.ndim==2 and c.shape[1]==8
            keep=np.any(np.isin(c,list(chosen)),axis=1)
            selected={int(el):tuple(int(n)for n in nodes if n in chosen)for el,nodes in zip(e[keep],c[keep])}
            expected={n:sum(n in ns for ns in selected.values())for n in chosen}
            assert min(expected.values())>0
            self.mesh[name]=(selected,expected);self.counts[name]=dict(n_instance_elements=len(e),n_selected_complete_adjacency_elements=len(selected),n_selected_nodes=len(chosen))

    def read(self,fr,odb):
        nodal={}
        for name,(selected,expected)in self.mesh.items():
            instance=odb.rootAssembly.instances[name]
            field=fr.fieldOutputs['S'].getSubset(region=instance,position=INTEGRATION_POINT,readOnly=ON)
            assert tuple(field.componentLabels)==('S11','S22','S33','S12','S13','S23')
            found=set();ledger=ExactContributionLedger()
            if str(field.values[0].precision)=='DOUBLE_PRECISION':
                for v in field.values:
                    e=int(v.elementLabel)
                    if e not in selected:continue
                    assert str(v.precision)=='DOUBLE_PRECISION' and v.integrationPoint==1
                    assert instance.getElementFromLabel(e).type=='C3D8R' and section_identity(v.sectionPoint) is None
                    value=np.asarray(v.dataDouble,dtype=float)
                    assert value.shape==(6,) and np.isfinite(value).all()
                    if not ledger.accept((name,e),(str(v.position),1,str(v.type)),value,v.localCoordSystemDouble):continue
                    found.add(e)
                    for n in selected[e]:nodal.setdefault((name,n),[]).append(value)
            for block in ([] if str(field.values[0].precision)=='DOUBLE_PRECISION' else field.bulkDataBlocks):
                elements=np.asarray(block.elementLabels);data=np.asarray(block.data)
                chosen_indices=np.nonzero(np.isin(elements,list(selected)))[0]
                for i in chosen_indices:
                    e=int(elements[i])
                    assert int(block.integrationPoints[i])==1
                    assert str(block.position)=='INTEGRATION_POINT' and block.baseElementType=='C3D8R'
                    assert section_identity(block.sectionPoint) is None
                    value=np.asarray(data[i],float)
                    assert value.shape==(6,) and np.isfinite(value).all()
                    basis=block.localCoordSystem
                    basis=None if basis is None else basis[i]
                    identity=(str(block.position),block.baseElementType,tuple(block.componentLabels),int(block.integrationPoints[i]),section_identity(block.sectionPoint))
                    if not ledger.accept((name,e),identity,value,basis):continue
                    found.add(e)
                    for n in selected[e]:nodal.setdefault((name,n),[]).append(value)
            assert found==set(selected),(name,'missing support elements')
            for n,count in expected.items():assert len(nodal[(name,n)])==count
            if ledger.exact_duplicate_count:
                self.__dict__.setdefault('duplicate_audit',[]).append(dict(instance=name,frame_description=fr.description,increment=int(fr.incrementNumber),step_time=float(fr.frameValue),exact_duplicates=ledger.exact_duplicate_count,unique_elements=len(found)))
        return nodal
