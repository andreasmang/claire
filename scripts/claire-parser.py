#!/usr/bin/python3

import argparse
import re
import sys


def flatten_list(l):
  if isinstance(l, list):
    if len(l) == 0:
      return None
    if len(l) == 1:
      return l[0]
  return l

def snip_float(name):
  return '(?P<%s>\d+\.\d+[eE+-]*\d*)'%name
def snip_int(name):
  return '(?P<%s>\d+)'%name

class claire_parse:
  def __init__(self, filename):
    self.lines = []
    try:
      with open(filename) as handle:
        for line in handle:
          self.lines.append(line)
    except:
      self.lines = filename.splitlines(True)
    self.start_re = re.compile("CLAIRE: Constrained Large Deformation Diffeomorphic Registration")
  
  def parse(self, regex, group_name, func=None):
    data = []
    for line in self.lines:
      res = self.start_re.search(line)
      if res:
        data.append([])
        continue
      res = regex.search(line)
      if res:
        if isinstance(group_name, list):
          entry = []
          for g in group_name:
            entry.append(res.group(g))
          if func:
            data[-1].append(func(*entry))
          else:
            data[-1].append(tuple(entry))
        else:
          if func:
            data[-1].append(func(res.group(group_name)))
          else:
            data[-1].append(res.group(group_name))
    for i, v in enumerate(data):
      data[i] = flatten_list(v)
    return data
  
  def runtime(self, arg):
    regex = re.compile('computation\s+finished\s+[^;]*;\s+%s'%snip_float("time"))
    return self.parse(regex, "time", float)
  
  def newton_iter(self, arg):
    regex = re.compile('\[\s+newton\s+iterations\s+%s'%snip_int("iter"))
    return self.parse(regex, "iter", int)
    
  def krylov_iter(self, arg):
    regex = re.compile('\[\s+hessian\s+matrix\s+vector\s+products\s+%s'%snip_int("iter"))
    return self.parse(regex, "iter", int)
    
  def det_grad(self, arg):
    regex = re.compile('det\(grad\(y\)\)\s+:\s+\(min, mean, max\)\s+=\s+\((%s[,\s]+%s[,\s]+%s\)'%(snip_float("min"),snip_float("mean"),snip_float("max")))
    return self.parse(regex, ["min","mean","max"], lambda l,m,h: (float(l), float(m), float(h)))
    
  def dim(self, arg):
    regex = re.compile('problem\s+dimensions\s+\(nx1,nx2,nx3,nt\)=\(%s,%s,%s,%s\)'%(snip_int("nx"),snip_int("ny"),snip_int("nz"),snip_int("nt")))
    return self.parse(regex, ["nx","ny","nz"], lambda x,y,z: (int(x), int(y), int(z)))
    
  def nt(self, arg):
    regex = re.compile('problem\s+dimensions\s+\(nx1,nx2,nx3,nt\)=\(%s,%s,%s,%s\)'%(snip_int("nx"),snip_int("ny"),snip_int("nz"),snip_int("nt")))
    return self.parse(regex, "nt", int)
  
  def processes(self, arg):
    regex = re.compile('network\s+dimensions\s+%sx%s'%(snip_int("px"),snip_int("px")))
    return self.parse(regex, ["px","py"], lambda px, py : int(px)*int(py))
    
  def domain(self, arg):
    regex = re.compile('network\s+dimensions\s+%sx%s'%(snip_int("px"),snip_int("px")))
    return self.parse(regex, ["px","py"], lambda px, py : (int(px), int(py)))
  
  def beta(self, arg):
    regex = re.compile('regularization\s+model\s+v\s+(?P<model>\S+)\s+\(beta=%s\)'%snip_float("beta"))
    return self.parse(regex, "beta", float)
  
  def zg_time(self, arg):
    ret = {}
    for val in arg:
      regex = re.compile('%s\s+:\s+%sx,\s+%s'%(val, snip_int("cnt"),snip_float("time")))
      ret[val] = self.parse(regex, "time", float)
    return ret
    
  def zg_cnt(self, arg):
    ret = {}
    for val in arg:
      regex = re.compile('%s\s+:\s+%sx,\s+%s'%(val, snip_int("cnt"),snip_float("time")))
      ret[val] = self.parse(regex, "cnt", int)
    return ret
    
  def zg(self, arg):
    ret = {}
    for val in arg:
      regex = re.compile('%s\s+:\s+%sx,\s+%s'%(val, snip_int("cnt"),snip_float("time")))
      ret[val] = self.parse(regex, ["cnt", "time"], lambda c, t: (int(c), float(t)))
    return ret

if __name__ == "__main__":
  parser = argparse.ArgumentParser()
  parser.add_argument("-r", "--runtime", help="parse for solver runtime", action="store_true")
  parser.add_argument("-N", "--newton-iter", help="parse for number of newton iterations", action="store_true")
  parser.add_argument("-K", "--krylov-iter", help="parse for number of krylov iterations", action="store_true")
  parser.add_argument("-d", "--det-grad", help="parse for (min, mean, max) det(grad(y))", action="store_true")
  parser.add_argument("-n", "--dim", help="parse for problem dimension (nx, ny, nz)", action="store_true")
  parser.add_argument("-t", "--nt", help="parse for number of timesteps", action="store_true")
  parser.add_argument("-P", "--processes", help="parse for number of processes", action="store_true")
  parser.add_argument("-D", "--domain", help="parse for number of processes per domain", action="store_true")
  parser.add_argument("-b", "--beta", help="parse for regularization parameter beta", action="store_true")
  parser.add_argument("-zgt", "--zg-time", help="parse for timing time with label", nargs='*')
  parser.add_argument("-zgn", "--zg-cnt", help="parse for timing count with label", nargs='*')
  parser.add_argument("-zg", "--zg", help="parse for timing count with label", nargs='*')
  parser.add_argument("-v", "--verbose", help="print the input data", action="store_true")
  parser.add_argument("file", help="file to parse", nargs='?')
  parser.add_argument("stdin", help="file to parse", nargs='?', type=argparse.FileType('r'), default=sys.stdin)
  args = parser.parse_args()

  filename = args.file
  if not sys.stdin.isatty():
    filename = args.stdin.read()
    
  if args.verbose:
    try:
      with open(filename) as handle:
        print(handle.read())
    except:
      print(filename)

  claire = claire_parse(filename)

  data = None

  for arg in vars(args):
    #if arg == "file" or arg == "stdin" or arg == "verbose":
    #  continue
    val = getattr(args, arg)
    if val:
      if not hasattr(claire, arg):
        print(arg, val)
        continue
      entry = getattr(claire, arg)(val)
      if data == None:
        data = [None]*len(entry)
      for i in range(len(data)):
        if data[i] == None:
          data[i] = {}
        if isinstance(entry, dict):
          for e in entry:
            if entry[e][i]:
              data[i]["%s_%s"%(arg,e)] = entry[e][i]
        else:
          data[i][arg] = entry[i]
  
  print(flatten_list(data))
      
