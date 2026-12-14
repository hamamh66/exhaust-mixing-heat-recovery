"""Optional download and integrity check for Zenodo record 21262042, v5."""
from pathlib import Path
import hashlib,urllib.request,shutil,pandas as pd
files={"AAU_air_speed_100_percent_load_period.csv":"6706f44b78645cd31a13fdabd4119b62","AAU_air_speed_25_percent_load_period.csv":"962a7b7e2d37a506285183477426d5dd","AAU_air_speed_50_percent_load_period.csv":"c179b934fa2783b850d4036b88800967","AAU_air_speed_75_percent_load_period.csv":"bc499b553d01c97c2b157df2645cb652","AAU_temperature_and_power_use_100_percent_load_period.csv":"0526c4fd9d06c9937d7766417354f99c","AAU_temperature_and_power_use_25_percent_load_period.csv":"00231d004182d9bf1e9f7ee7d68e3dc5","AAU_temperature_and_power_use_50_percent_load_period.csv":"d2049ae47c781903f62e2e353f4904d1","AAU_temperature_and_power_use_75_percent_load_period.csv":"93866feca3824765b2714d56266d900f"}
def acquire(load=50,kind="temperature"):
    dest=Path('AAU_v5');dest.mkdir(exist_ok=True)
    selected=[name for name in files if kind in name and f'_{load}_percent_load_period' in name]
    assert len(selected)==1
    for name in selected:
        p=dest/name
        if not p.exists():
            tmp=p.with_suffix('.partial')
            with urllib.request.urlopen('https://zenodo.org/records/21262042/files/'+name+'?download=1',timeout=120) as src,tmp.open('wb') as out:shutil.copyfileobj(src,out)
            if hashlib.md5(tmp.read_bytes()).hexdigest()!=files[name]:raise ValueError('Checksum mismatch '+name)
            tmp.replace(p)
        assert hashlib.md5(p.read_bytes()).hexdigest()==files[name]
        sample=pd.read_csv(p,sep=None,engine='python',nrows=5)
        print(name,sample.columns.tolist())
        print(sample.head(2))
# Call acquire(50) on an internet-connected kernel. Other loads: 25, 75, 100.
