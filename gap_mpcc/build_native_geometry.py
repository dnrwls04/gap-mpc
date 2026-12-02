"""Build the optional geometry kernel before starting the controller."""
import os
import subprocess
from native_geometry import SOURCE,library_path

if __name__=='__main__':
    path=library_path();path.parent.mkdir(parents=True,exist_ok=True)
    temporary=path.with_suffix('.tmp.so')
    subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3','-fPIC','-shared',str(SOURCE),'-o',str(temporary)],check=True)
    temporary.replace(path)
    print(path)
