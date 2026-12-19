from lossless_numeric_io import writer as lossless_writer, DictWriter as LosslessDictWriter, join_floats, metadata_text, native_data, native_system
import math

def canonical(value):
    if value is None:return None
    if hasattr(value,'tolist'):value=value.tolist()
    if isinstance(value,(list,tuple)):return tuple(canonical(x)for x in value)
    if isinstance(value,(int,float)):
        if not math.isfinite(value):raise ValueError('Non-finite native payload')
        return float(value)
    return str(value)

class ExactContributionLedger:
    def __init__(self):self.records={};self.exact_duplicate_count=0
    def accept(self,key,identity,values,basis):
        payload=(canonical(identity),canonical(values),canonical(basis))
        if key in self.records:
            if self.records[key]!=payload:raise ValueError('Conflicting repeated native contribution: '+repr(key))
            self.exact_duplicate_count+=1
            return False
        self.records[key]=payload
        return True

def section_identity(sp):
    return None if sp is None else (int(sp.number),str(sp.description))

def unique_beam_values(field,field_name,instance_name,ledger):

    for v in field.values:
        sp=section_identity(v.sectionPoint)
        key=(field_name,instance_name,int(v.elementLabel),int(v.integrationPoint),sp,str(v.position))
        identity=(tuple(field.componentLabels),str(v.type),sp,str(v.position))
        if ledger.accept(key,identity,native_data(v),native_system(v)):yield v
