"""Recover only the published terrain and point arrays from the version 1.2.0 HTML widget."""
import argparse
import hashlib
from html.parser import HTMLParser
import json
from pathlib import Path

class DataReader(HTMLParser):
    def __init__(self):
        super().__init__(); self.data=[]; self.active=False
    def handle_starttag(self,tag,attrs):
        if tag=='script': self.active=dict(attrs).get('type')=='application/json'
    def handle_data(self,value):
        if self.active:self.data.append(value)
    def handle_endtag(self,tag):
        if tag=='script':self.active=False

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('widget',type=Path);parser.add_argument('destination',type=Path);args=parser.parse_args()
    src=args.widget.read_bytes();reader=DataReader();reader.feed(src.decode());data=json.loads(''.join(reader.data))['x']['data']
    surf,marks=data;assert surf['type']=='surface' and marks['type']=='scatter3d' and len(marks['z'])==110
    frozen={'source_widget_sha256':hashlib.sha256(src).hexdigest(),'surface':{k:surf[k] for k in ('x','y','z')},'markers':{k:marks[k] for k in ('x','y','z')}}
    frozen['markers']['net']=marks['marker']['color']
    args.destination.write_text(json.dumps(frozen,separators=(',',':'),allow_nan=False)+'\n')
