"""Chunked checkpoint transport with a durable, hash-verified safe marker."""
import ctypes as ct
import hashlib
import json
import os
from pathlib import Path
import struct

CAP=4_000_000
HEADER=struct.Struct('<8sIQQ')
MAGIC=b'P2CCKPT2'
SCHEMA=2
PAYLOAD=CAP-HEADER.size-1
WRITE=ct.CFUNCTYPE(ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_size_t)
READ=ct.CFUNCTYPE(ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_size_t)
RECORD=struct.Struct('<Q9d'+'IIdd'*6)


def require(ok,error):
    if not ok:
        raise ValueError(error)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def canonical(value):
    return (json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False)+'\n').encode('ascii')


def sync(path):
    fd=os.open(str(path),os.O_RDONLY|os.O_DIRECTORY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def put(path,blob):
    require(len(blob)<=CAP and not path.is_symlink(),'checkpoint public file limit or link')
    if str(path).startswith('/public/'):
        fs=os.statvfs(str(path.parent))
        require((fs.f_blocks-fs.f_bfree)*100<95*fs.f_blocks,'public occupancy must stay below 95%')
    with path.open('xb') as f:
        require(f.write(blob)==len(blob),'short checkpoint write')
        f.flush()
        os.fsync(f.fileno())


class ChunkWriter:
    """Never buffer more than one file-sized payload on the Python side."""
    def __init__(self,path):
        self.root=Path(path)
        require(self.root.parent.is_dir() and self.root.parent.resolve()==self.root.parent,
                'checkpoint parent must be a real directory')
        self.root.mkdir()
        sync(self.root.parent)
        self.pending=bytearray()
        self.part_pins=[]
        self.identity=hashlib.sha256()
        self.count=0
        self.error=None
        self.completed=False
        self.callback=WRITE(self._callback)

    def _flush(self):
        if not self.pending:
            return
        index=len(self.part_pins)
        head=HEADER.pack(MAGIC,SCHEMA,index,len(self.pending))
        blob=head+self.pending
        name='chunk_%06d.bin'%index
        put(self.root/name,blob)
        self.part_pins.append(dict(name=name,bytes=len(blob),sha256=digest(blob)))
        self.pending.clear()

    def write(self,data):
        require(not self.completed,'completed checkpoint is immutable')
        data=memoryview(data).cast('B')
        cursor=0
        while cursor<len(data):
            end=min(len(data),cursor+PAYLOAD-len(self.pending))
            block=data[cursor:end]
            self.identity.update(block)
            self.pending.extend(block)
            self.count+=len(block)
            cursor=end
            if len(self.pending)==PAYLOAD:
                self._flush()

    def _callback(self,_context,pointer,size):
        try:
            require(not self.error,'checkpoint callback already failed')
            require(pointer or size==0,'missing write buffer')
            at=0
            while at<size:
                take=min(size-at,PAYLOAD)
                self.write(ct.string_at(pointer+at,take))
                at+=take
            return 0
        except Exception as exc:
            self.error=exc
            return 1

    def finish(self,identity):
        if self.error is not None:
            raise self.error
        require(not self.completed and self.count>0,'nonempty checkpoint required')
        self._flush()
        expected=dict(schema=SCHEMA,scope=identity,bytes=self.count,sha256=self.identity.hexdigest(),
                      parts=self.part_pins)
        manifest=canonical(expected)
        put(self.root/'manifest.json',manifest)
        sync(self.root)
        # Validate actual extents before writing an unambiguous durable marker.
        checker=ChunkReader(self.root,identity,allow_uncommitted=True)
        while checker.remaining:
            checker.read(min(checker.remaining,PAYLOAD))
        checker.finish()
        put(self.root/'SAFE.json',canonical(dict(manifest_sha256=digest(manifest),durable=True)))
        sync(self.root)
        self.completed=True
        return expected


class ChunkReader:
    def __init__(self,root,identity,allow_uncommitted=False):
        self.root=Path(root)
        require(self.root.is_dir() and self.root.resolve()==self.root,'checkpoint root link or missing')
        for filename in ('manifest.json',) if allow_uncommitted else ('manifest.json','SAFE.json'):
            p=self.root/filename
            require(p.is_file() and not p.is_symlink() and 0<p.stat().st_size<=CAP,
                    'invalid checkpoint metadata path')
        raw=(self.root/'manifest.json').read_bytes()
        self.manifest=json.loads(raw)
        require(self.manifest['schema']==SCHEMA and self.manifest['scope']==identity,
                'checkpoint inputs or schema changed')
        if not allow_uncommitted:
            safe=json.loads((self.root/'SAFE.json').read_bytes())
            require(safe==dict(manifest_sha256=digest(raw),durable=True),'missing durable checkpoint identity')
        self.remaining=self.manifest['bytes']
        require(type(self.remaining) is int and self.remaining>0,'checkpoint declared size')
        self.parts=self.manifest['parts']
        require(bool(self.parts) and all(type(row['bytes']) is int and
            HEADER.size<row['bytes']<=CAP for row in self.parts),'checkpoint part manifest extent')
        require(sum(row['bytes']-HEADER.size for row in self.parts)==self.remaining,
                'checkpoint payload differs from part amounts')
        self.next_index=0
        self.payload=b''
        self.offset=0
        self.identity=hashlib.sha256()
        self.error=None
        self.callback=READ(self._callback)

    def _chunk(self):
        require(self.next_index<len(self.parts),'truncated checkpoint')
        entry=self.parts[self.next_index]
        name='chunk_%06d.bin'%self.next_index
        require(entry['name']==name,'checkpoint ordinal or path changed')
        path=self.root/name
        require(path.is_file() and not path.is_symlink() and path.stat().st_size==entry['bytes'],
                'checkpoint part extent changed')
        blob=path.read_bytes()
        require(digest(blob)==entry['sha256'],'checkpoint part SHA mismatch')
        header=HEADER.unpack_from(blob)
        require(header==(MAGIC,SCHEMA,self.next_index,len(blob)-HEADER.size),
                'checkpoint part header mismatch')
        self.payload=memoryview(blob)[HEADER.size:]
        self.offset=0
        self.next_index+=1

    def pieces(self,n):
        require(0<=n<=self.remaining,'checkpoint consumer exceeded payload')
        while n:
            if self.offset==len(self.payload):
                self._chunk()
            count=min(n,len(self.payload)-self.offset)
            part=self.payload[self.offset:self.offset+count]
            self.offset+=count
            self.remaining-=count
            self.identity.update(part)
            n-=count
            yield part

    def read(self,n):
        return b''.join(self.pieces(n))

    def _callback(self,_context,pointer,n):
        try:
            require(not self.error,'checkpoint callback already failed')
            require(n==0 or pointer,'missing read buffer')
            at=0
            for part in self.pieces(n):
                ct.memmove(pointer+at,part.tobytes(),len(part))
                at+=len(part)
            return 0
        except Exception as exc:
            self.error=exc
            return 1

    def finish(self):
        if self.error is not None:
            raise self.error
        require(self.remaining==0 and self.next_index==len(self.parts)
                and self.identity.hexdigest()==self.manifest['sha256'],
                'checkpoint logical extent or SHA mismatch')

