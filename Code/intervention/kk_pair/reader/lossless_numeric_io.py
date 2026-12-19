import csv,json,math

def is_float_scalar(value):
    if isinstance(value,float):return True
    dtype=getattr(value,'dtype',None)
    return dtype is not None and getattr(dtype,'kind',None)=='f' and getattr(value,'ndim',0)==0

def float_text(value):
    if not is_float_scalar(value):raise TypeError('float_text requires a floating scalar, not an ID or string')
    dtype=getattr(value,'dtype',None)
    if dtype is not None and dtype.itemsize>8:raise TypeError('Unsupported floating storage wider than binary64')
    exact=float(value)
    if not math.isfinite(exact):raise ValueError('Nonfinite floating payload is not a valid exact export')
    return format(exact,'.17g')

def scalar(value):
    return float_text(value) if is_float_scalar(value) else value

def join_floats(values):
    return ';'.join(float_text(value) for value in values)

def metadata_text(value):

    if is_float_scalar(value):
        token=float_text(value)


        return token if any(c in token for c in '.eE') else token+'.0'
    if hasattr(value,'tolist'):value=value.tolist()
    if isinstance(value,list):return '['+', '.join(metadata_text(x) for x in value)+']'
    if isinstance(value,tuple):return '('+', '.join(metadata_text(x) for x in value)+(',' if len(value)==1 else '')+')'
    if value is None:return 'None'
    if isinstance(value,(str,int,bool)):return repr(value)
    raise TypeError('Unsupported native coordinate metadata type: '+type(value).__name__)

class _Writer:
    def __init__(self,stream,*args,**kwargs):self._writer=csv.writer(stream,*args,**kwargs)
    def writerow(self,row):return self._writer.writerow([scalar(x) for x in row])
    def writerows(self,rows):
        for row in rows:self.writerow(row)
    def __getattr__(self,name):return getattr(self._writer,name)

def writer(stream,*args,**kwargs):return _Writer(stream,*args,**kwargs)

class DictWriter(csv.DictWriter):
    def writerow(self,rowdict):return super().writerow({key:scalar(value) for key,value in rowdict.items()})
    def writerows(self,rowdicts):
        for row in rowdicts:self.writerow(row)

def native_precision(value):
    precision=str(value.precision)
    if precision not in ('SINGLE_PRECISION','DOUBLE_PRECISION'):raise ValueError('Unknown native FieldValue precision: '+precision)
    return precision

def native_data(value):
    return value.dataDouble if native_precision(value)=='DOUBLE_PRECISION' else value.data

def native_system(value):
    return value.localCoordSystemDouble if native_precision(value)=='DOUBLE_PRECISION' else value.localCoordSystem
