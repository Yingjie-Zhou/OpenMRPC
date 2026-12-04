"""Native ABI and immutable certified source table bindings."""
import ctypes as ct
import hashlib
import json
import math
from pathlib import Path
import stat
import struct

from .records import RECORD, ChunkWriter, ChunkReader, READ, WRITE, require

RELEASE = Path(__file__).resolve().parents[1]
INPUT_ROOT = RELEASE.parents[1] / 'mrpcsim_runs/p2c_step2_verify'
SOURCE_CERT_SHA = '1449424404b8b10cac6b9e0c228c13f3973914e7fbea3c541f9e23f6baf6d517'
INPUT_SHA = 'e79856317057d65ca7f78907d738f6386812de697774e7ec764aa079e1cf833e'
PALETTE = struct.Struct('<IIQd')
MAX_STEP = .25
NEAR_MERGE = .001
LOW_START = 1885.
LOW_END = 7540.


def artifact(path, cap=None):
    path = Path(path)
    meta = path.lstat()
    require(path.is_absolute() and path.resolve()==path and stat.S_ISREG(meta.st_mode)
            and (cap is None or meta.st_size <= cap), 'invalid artifact path or size: '+str(path))
    h = hashlib.sha256()
    size = 0
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
            size += len(block)
    require(size == meta.st_size, 'artifact changed size: '+str(path))
    return dict(path=str(path), bytes=size, sha256=h.hexdigest())


def read_pinned(ref):
    path = Path(ref['path'])
    require(artifact(path, 5_000_000-1)==ref, 'artifact differs from control SHA256: '+str(path))
    body = path.read_bytes()
    require(len(body)==ref['bytes'] and hashlib.sha256(body).hexdigest()==ref['sha256'], 'read differs from SHA256')
    return body


D=ct.c_double
Q=ct.c_uint64
U=ct.c_uint32
P=ct.c_void_p
Z=ct.c_size_t


class Config(ct.Structure):
    _fields_=[(k,D) for k in ('lx','lz','rho','base_gap','max_step_s','near_merge_s','low_start_k',
                              'low_end_k','guard_s')]+[
              (k,Q) for k in ('selection_seed','reservoir_seed','reservoir_capacity')]+[
              (k,U) for k in ('nx','nz','contact','arm','threads','local_enabled')]


class Palette(ct.Structure):
    _fields_=[('member_id',U),('allow_bounded_open_tail',U),('lineage',Q),('voltage',D)]


class Pair(ct.Structure):
    _fields_=[('left',U),('right',U),('left_weight',D),('right_weight',D)]


class Record(ct.Structure):
    _fields_=[('id',Q),('time_s',D),('x_m',D),('z_m',D),('voltage',D*6),('donors',Pair*6)]


class Stats(ct.Structure):
    _fields_=[(k,Q) for k in ('events','source_knots','global_steps','impulses','local_inputs')]+[
              (k,D) for k in ('time_s','coordinator_wall_s','global_wall_s','local_wall_s',
                              'query_wall_s','retired_open_signed_gas_C')]+[
              ('retired_open_sources',Q),('beam_off',U)]


def bound(lib,name,restype,*args):
    f=getattr(lib,'p2c_engine_'+name)
    f.argtypes=args
    f.restype=restype
    return f


def config(rho,length,grid,contact,arm,threads,local,cap=100000,max_step=MAX_STEP):
    return Config(length,length,rho,1900.,max_step,NEAR_MERGE,LOW_START,LOW_END,1.e-7,
                  71280723510931,94468052413,cap,grid,grid,contact,arm,threads,local)


def packed(record):
    pairs=tuple(v for d in record.donors for v in (d.left,d.right,d.left_weight,d.right_weight))
    return RECORD.pack(record.id,record.time_s,record.x_m,record.z_m,*record.voltage,*pairs)


class Engine:
    def __init__(self,lib,spec,table,palette,epoch_s=None,width_channels=3):
        require(ct.sizeof(Record)==RECORD.size and ct.sizeof(Palette)==PALETTE.size,
                'native ABI record size')
        self.err=bound(lib,'error',ct.c_char_p)
        create_args=(ct.POINTER(Config),ct.c_char_p,ct.POINTER(Palette),Z)
        require(width_channels in (2,3) and (epoch_s is not None or width_channels==3),
                'epoch width channels')
        if epoch_s is None:
            create=bound(lib,'create',P,*create_args)
            epoch_args=()
        elif width_channels==3:
            create=bound(lib,'create_epoch',P,*(create_args+(D,)))
            epoch_args=(epoch_s,)
        else:
            create=bound(lib,'create_epoch_step3',P,*(create_args+(D,U)))
            epoch_args=(epoch_s,width_channels)
        self._destroy=bound(lib,'destroy',None,P)
        self._event=bound(lib,'event',ct.c_int,P,Q,D,D,D,ct.POINTER(Pair),ct.POINTER(Record))
        self._advance=bound(lib,'advance',ct.c_int,P,D)
        self._recover=bound(lib,'recover',ct.c_int,P,D,U)
        self._recover_to=(bound(lib,'recover_to',ct.c_int,P,D,U)
                          if hasattr(lib,'p2c_engine_recover_to') else None)
        self._recover_refined_to=(bound(lib,'recover_refined_to',ct.c_int,P,D,U)
                                 if hasattr(lib,'p2c_engine_recover_refined_to') else None)
        self._save=bound(lib,'save',ct.c_int,P,WRITE,P)
        self._restore=bound(lib,'restore',ct.c_int,P,READ,P)
        self._measure=bound(lib,'measure',ct.c_int,P,ct.POINTER(Stats))
        self._count=bound(lib,'contact_count',ct.c_int,P)
        self._charges=bound(lib,'charges',ct.c_int,P,ct.POINTER(D),ct.POINTER(D),Z)
        self.nr=len(palette)//PALETTE.size
        self.palette=(Palette*self.nr).from_buffer_copy(palette)
        args=(ct.byref(spec),str(table).encode('ascii'),self.palette,self.nr)
        self.handle=create(*(args+epoch_args))
        if not self.handle:
            raise ValueError('native create: '+self.err().decode())
        self.record=Record()

    def status(self,nr):
        if nr:
            raise ValueError('native returned %d: %s'%(nr,self.err().decode()))

    def __enter__(self):
        return self

    def __exit__(self,*args):
        self._destroy(self.handle)

    def event(self,row):
        i,t,x,z,fixed=row
        self.status(self._event(self.handle,i,t,x,z,fixed,ct.byref(self.record)))
        return packed(self.record)

    def advance(self,time_s):
        self.status(self._advance(self.handle,time_s))

    def recover(self,duration,steps=64):
        self.status(self._recover(self.handle,duration,steps))

    def recover_to(self,absolute_time_s,quiet_steps=64,refined=False):
        fn=self._recover_refined_to if refined else self._recover_to
        require(fn is not None,'absolute BeamOff observation unavailable')
        self.status(fn(self.handle,absolute_time_s,quiet_steps))

    def save(self,path,identity):
        out=ChunkWriter(path)
        self.status(self._save(self.handle,out.callback,None))
        return out.finish(identity)

    def restore(self,path,identity):
        source=ChunkReader(path,identity)
        self.status(self._restore(self.handle,source.callback,None))
        source.finish()

    def charges(self):
        count=self._count(self.handle)
        require(count>=0,'native contact count')
        floating=(D*5)()
        contact=(D*count)()
        self.status(self._charges(self.handle,floating,contact,count))
        return list(floating),list(contact)

    def stats(self):
        out=Stats()
        self.status(self._measure(self.handle,ct.byref(out)))
        return {k:getattr(out,k) for k,_ in out._fields_}


def regular_pin(path,sha):
    result=artifact(path)
    require(result['sha256']==sha,'runtime input changed '+str(path))
    return result


def inputs(rho):
    p=regular_pin(INPUT_ROOT/'verified_step2_inputs.json',INPUT_SHA)
    s=regular_pin(INPUT_ROOT/'runtime_source_certificate.json',SOURCE_CERT_SHA)
    inputs_doc=json.loads(read_pinned(p))
    cert=json.loads(read_pinned(s))
    descriptor=next(x['manifest'] for x in cert['tables'] if x['summary']['rho_ohm_m']==rho)
    table=json.loads(read_pinned(descriptor))
    require(table['terminal_face_error_C']==0 and table['terminal_floating_error_C']==0
            and table['full_readback_pass'] and table['max_continuous_response_fraction']<.002,
            'strict verified runtime source descriptor')
    root=Path(descriptor['path']).parent
    require(root==INPUT_ROOT/'runtime_sources'/str(rho),'exact table path')
    for x in [table['index']]+table['shards']:
        require(Path(x['path']).parent==root and x['bytes']<=4_000_000,'runtime file boundaries')
        read_pinned(x)
    return root,read_pinned(inputs_doc['train_palette']),descriptor,inputs_doc

