"""Retrieve selected ZIP members without downloading the 78.8 GB archive."""
import argparse,csv,gzip,hashlib,io,os,struct,subprocess,tempfile,urllib.request,zipfile,zlib
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
URL='https://data.bris.ac.uk/datasets/405xnm7ei36d2cj65nrirg3ip/LUCAdivtimes.zip'
SIZE=78762109363
ETAG='"665d9020-12569669b3"'
def digest(x):return hashlib.sha256(x).hexdigest()
def fetch_range(a,n):
    assert 0<=a and 0<n<30_000_000 and a+n<=SIZE
    req=urllib.request.Request(URL,headers={'Accept-Encoding':'identity','Range':f'bytes={a}-{a+n-1}'})
    with urllib.request.urlopen(req,timeout=60) as r:
        if r.status!=206 or r.headers['Content-Range']!=f'bytes {a}-{a+n-1}/{SIZE}' or r.headers.get('ETag')!=ETAG:
            raise RuntimeError('Archive identity or byte-range response changed; inspect upstream version before retrying')
        data=r.read(n+1)
    assert len(data)==n
    return data
def extract(row):
    a,c,n,crc=[int(row[k]) for k in ('offset','compressed_bytes','bytes','crc32')]
    header=fetch_range(a,30)
    assert header[:4]==b'PK\x03\x04'
    method=struct.unpack_from('<H',header,8)[0]
    l,e=struct.unpack_from('<HH',header,26)
    assert fetch_range(a+30,l).decode()==row['archive_member']
    raw=fetch_range(a+30+l+e,c)
    if method==0:data=raw
    elif method==8:data=zlib.decompress(raw,-15)
    elif method==9:
        # Info-ZIP supports Deflate64. Construct a single-member in-memory archive.
        k=struct.pack('<5H3I2H',21,0,method,0,0,crc,c,n,1,0)
        x=b'PK\x03\x04'+k+b'x'+raw
        y=b'PK\x01\x02'+bytes([21,0])+k+bytes(14)+b'x'
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'member.zip';p.write_bytes(x+y+struct.pack('<4s4H2IH',b'PK\x05\x06',0,0,1,1,len(y),len(x),0))
            data=subprocess.check_output(['unzip','-p',str(p)],timeout=90)
    else:raise ValueError(f'Unsupported ZIP compression {method}')
    assert len(data)==n and zlib.crc32(data)==crc
    if row['sha256']:assert digest(data)==row['sha256']
    return data
def compact(name,data):
    if name.startswith('2_') and name.endswith('mcmc.txt'):
        return b''.join(b' '.join(x[i] for i in (0,1,2,122,246,247,248))+b'\n' if len(x)==249 else b'partial\n' for x in map(bytes.split,data.splitlines(keepends=True)))
    return data
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--output',type=Path,default=ROOT/'inputs')
    p.add_argument('--group',choices=['historical','likelihood','all'],default='all')
    p.add_argument('--local-zip',type=Path,help='Already downloaded original ZIP (requires unzip for Deflate64)')
    p.add_argument('--only',help='Select one manifest member by name')
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=True)
    rows=list(csv.DictReader((ROOT/'data/archive_members.tsv').open(),delimiter='\t'))
    inventory={f"{r['model']}_{r['chain']}_mcmc.txt":r['compact_sha256'] for r in csv.DictReader((ROOT/'data/historical_trace_inventory.tsv').open(),delimiter='\t')}
    for row in rows:
        name=row['name'];historical=name.startswith(('2_','5_'))
        if args.only and name!=args.only:continue
        if not args.only and args.group=='historical' and not historical and name not in ('tree','rate_tree'):continue
        if not args.only and args.group=='likelihood' and historical:continue
        target=args.output/(name+'.gz')
        if target.exists():
            data=gzip.open(target,'rb').read()
            expected=inventory.get(name,row['sha256'])
            if expected and digest(data)==expected:continue
            if not expected and len(data)==int(row['bytes']) and zlib.crc32(data)==int(row['crc32']):continue
            raise ValueError(f'Existing input fails validation: {name}')
        if args.local_zip:
            data=subprocess.check_output(['unzip','-p',str(args.local_zip),row['archive_member']],timeout=120)
            assert len(data)==int(row['bytes']) and zlib.crc32(data)==int(row['crc32'])
            if row['sha256']:assert digest(data)==row['sha256']
        else:data=extract(row)
        data=compact(name,data)
        if name in inventory:assert digest(data)==inventory[name]
        temp=target.with_suffix('.tmp')
        temp.write_bytes(gzip.compress(data,compresslevel=1,mtime=0));temp.replace(target)
        print(name,len(data),digest(data),flush=True)
if __name__=='__main__':main()
