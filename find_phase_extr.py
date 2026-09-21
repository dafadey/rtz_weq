#!/usr/bin/python3
import threading
import os
import math
import numpy
import matplotlib.pyplot as plt

#Kerr = '0.0377'
#Kerr = '0.017'

Kerr = '0.00754' #default
#Kerr = '0'
#airDensity = '0.0122' #default
airDensity = '0'
ampW2 = '0.00005'
default_prefix = 'P0'
default_prefix_final = 'P0_FINAL'
prefix = ''
skips = 'skipPics=1 skip1D=1 skipSources=1 dynamic_save_interval=0 saveW3envelope=0'
params=['Kerr='+Kerr,'airDensity='+airDensity] 
draw_interval = 'draw_interval=0'
#amps=['0.00005','0.000075','0.0001','0.00013','0.00017','0.0002','0.00025','0.0003']
#amps=['0.00015','0.000185','0.000225']

#amps=['0.00005','0.000075','0.0001','0.00013', '0.00015','0.00017', '0.000185', '0.0002', '0.000225', '0.00025', '0.0003']
#small sets

amps=['0.0001', '0.00017', '0.00025']

#amps=['0.00005','0.000075','0.0001','0.00013','0.00017', '0.0002', '0.00025', '0.0003']
#amps=['0.00015','0.000185','0.000225']

#amps=['0.0002','0.0004','0.0006','0.0008','0.001','0.0012','0.0014','0.0016', '0.0018', '0.002']

workers_count = 8

def cmd(amp, phase, timeshift2w):
  cmd2run = './harm prefix="'+prefix+'" ampW0='+amp+' ampW2='+ampW2+' phase2w='+str(phase)+' timeshift2w='+str(timeshift2w)
  for i in params:
    cmd2run = cmd2run + ' ' + i
  cmd2run = cmd2run +' '+draw_interval+' '+skips
  return cmd2run	

def datapath(amp, phase, timeshift2w):
  path = prefix+'_harm_ampW0='+str(amp)+'_ampW2='+ampW2+'_phase2w='+str(phase)+'_timeshift2w='+str(timeshift2w)+'_'
  for i in params:
    path = path + i + '_'
  return path

w3FilePostfix = '/pics/res/field_energy0030969.dat'

def getW3(path):
  w3=0
  with open(path+w3FilePostfix , 'r') as file:
    line_id=0
    for line in file:
      word_id=0
      for word in line.split():
        if line_id == 4 and word_id == 2:
          w3 = word
        word_id+=1
      line_id+=1
  return float(w3)

class task:
#  def __init__(self, cmd, path, amp, phase, timeshift2w, w3, minmax='none'):
#    self.cmd = cmd
#    self.path = path
#    self.amp = amp
#    self.phase = phase
#    self.timeshift2w = timeshift2w
#    self.w3 = w3
#    self.minmax = minmax

  def __init__(self, amp, phase, timeshift2w, w3, minmax='none'):
    self.cmd = cmd(amp, phase, timeshift2w)
    self.path = datapath(amp, phase, timeshift2w)
    self.amp = amp
    self.phase = phase
    self.timeshift2w = timeshift2w
    self.w3 = w3
    self.minmax = minmax

  def __str__(self):
    return 'cmd='+self.cmd+', path='+self.path+', amp='+str(self.amp)+' phase2w='+str(self.phase)+' timeshift2w='+str(self.timeshift2w)+' w3='+str(self.w3)

def run(arg):
    #print('running: ' + arg)
    os.system(arg)
    
def run_pool(pool):
  threads = []
  n = min(workers_count, len(pool));
  for i in range(0, n):
      t = threading.Thread(name='thread_'+str(i), target=run, args=[pool[i].cmd+' GPU2use='+str(i)+' 2>/dev/null 1>/dev/null'])
      threads.append(t)

  for i in range(0, n):
      threads[i].start()

  for i in range(0, n):
      threads[i].join()

#runs all tasks whose pathes do not exist
def run_tasks(tasks):
  pool=[]
  for t in tasks:
    if os.path.exists(t.path) == False or (os.path.exists(t.path) == True and os.path.exists(t.path+w3FilePostfix) == False):
      pool.append(t)
    if len(pool) == workers_count:
      run_pool(pool)
      pool=[]
  #last chunk
  if len(pool) != 0:
    run_pool(pool)
    pool=[]

  for t in tasks:
    t.w3 = getW3(t.path)

#analysis

def balance(x, y):
  return min(x/y, y/x)

critical_balance = 0.3

def phasemix(frac0, phase0, frac1, phase1): # phase1 > phase0
  if(abs(phase1 - phase0) > .5 * math.pi):
    res=.0
    if phase1 > phase0 :
      res = (phase0+math.pi) * frac0 + phase1 * frac1
    else:    
      res = phase0 * frac0 + (phase1+math.pi) * frac1
    return res if res < math.pi else res - math.pi
  else:
    return phase0*frac0+phase1*frac1

def gentasks(tasks):  
  phasew3 = []
  newtasks = []
  for i in range(0, len(tasks)):
    t = tasks[i];
    phasew3.append([t.phase, t.w3])
    if i+1 == len(tasks) or tasks[i+1].amp != tasks[i].amp: #add new tasks
      amp = t.amp
      timeshift2w = t.timeshift2w
      maxw3=0
      minw3=1e17
      maxw3i=0
      minw3i=0
      for j in range(0, len(phasew3)):
        if phasew3[j][1] > maxw3:
          maxw3 = phasew3[j][1]
          maxw3i = j
        if phasew3[j][1] < minw3:
          minw3 = phasew3[j][1]
          minw3i = j
      n = len(phasew3)
      rminphasew3 = phasew3[(minw3i+1)%n]
      lminphasew3 = phasew3[minw3i-1]
      lmindiff = lminphasew3[1] - phasew3[minw3i][1]
      rmindiff = rminphasew3[1] - phasew3[minw3i][1]
      rmaxphasew3 = phasew3[(maxw3i+1)%n]
      lmaxphasew3 = phasew3[maxw3i-1]
      lmaxdiff = - lmaxphasew3[1] + phasew3[maxw3i][1]
      rmaxdiff = - rmaxphasew3[1] + phasew3[maxw3i][1]

      newphases = []
      
      if lmindiff < .3 * rmindiff:
        newphases.append(phasemix(.75,lminphasew3[0],.25,phasew3[minw3i][0]))
        newphases.append(phasemix(.25,lminphasew3[0],.75,phasew3[minw3i][0]))
      elif rmindiff < .3 * lmindiff:
        newphases.append(phasemix(.75,phasew3[minw3i][0],.25,rminphasew3[0]))
        newphases.append(phasemix(.25,phasew3[minw3i][0],.75,rminphasew3[0]))
      else:
        newphases.append(phasemix(.5,lminphasew3[0],.5,phasew3[minw3i][0]))
        newphases.append(phasemix(.5,rminphasew3[0],.5,phasew3[minw3i][0]))

      if lmaxdiff < .3 * rmaxdiff:
        newphases.append(phasemix(.75,lmaxphasew3[0],.25,phasew3[maxw3i][0]))
        newphases.append(phasemix(.25,lmaxphasew3[0],.75,phasew3[maxw3i][0]))
      elif rmaxdiff < .3 * lmaxdiff:
        newphases.append(phasemix(.75,phasew3[maxw3i][0],.25,rmaxphasew3[0]))
        newphases.append(phasemix(.25,phasew3[maxw3i][0],.75,rmaxphasew3[0]))
      else:
        newphases.append(phasemix(.5,lmaxphasew3[0],.5,phasew3[maxw3i][0]))
        newphases.append(phasemix(.5,rmaxphasew3[0],.5,phasew3[maxw3i][0]))
      
      for phase in newphases:
        newtasks.append(task(amp, phase, timeshift2w, 0))
      
      phasew3 = []

  return newtasks
  
  
def inject(newtasks, tasks):
  for t in newtasks:
    amp = t.amp
    phase = t.phase
    prevphase = .0
    inside = True if amp == tasks[0].amp else False 
    found = False 
    for i in range(0, len(tasks)):
      
      if tasks[i].amp == amp:
        inside = True
        found = True
      if i+1 != len(tasks) and tasks[i].amp != amp:
        inside = False
        if found == True:
          #print('inserting '+str(amp)+' ' + str(phase) + ' at ' +str(i))
          tasks.insert(i, t)
          break
        else:
          continue
      nextphase = tasks[i].phase
      if prevphase < phase and phase < nextphase :
        #print('inserting '+str(amp)+' ' + str(phase) + ' at ' +str(i))
        tasks.insert(i, t)
        inside = False
        found = False
        break
      prevphase = tasks[i].phase
    
    if inside == True and found == True:
      #print('inserting '+str(amp)+' ' + str(phase) + ' at ' +str(len(tasks)))
      tasks.append(t)

def getOptimal(p0, w0, p1, w1, p2, w2):
  mat=numpy.array([[p0**2, p0, 1],[p1**2, p1, 1],[p2**2, p2, 1]])
  rhs=numpy.array([w0, w1, w2])
  [a,b,c] = numpy.linalg.solve(mat, rhs)
  return -b / (2*a)

def wrapPhases(p0,p1,p2):
  full = math.pi
  half = full/2
  correct = True if abs(p0 - p1) > half or abs(p0 - p2) > half or abs(p2 - p1) > half else False
  _p0 = p0
  _p1 = p1
  _p2 = p2
  if correct == True:
    _p0 = _p0 if _p0 > half else _p0+full
    _p1 = _p1 if _p1 > half else _p1+full
    _p2 = _p2 if _p2 > half else _p2+full
  return [_p0, _p1, _p2]

def genOptimalTasks(tasks):
  phasew3 = []
  newtasks = []
  for i in range(0, len(tasks)):
    t = tasks[i]
    phasew3.append([t.phase, t.w3])
    if i+1 == len(tasks) or tasks[i+1].amp != tasks[i].amp: #add new tasks
      amp = t.amp
      timeshift2w = t.timeshift2w
      maxw3=0
      minw3=1e17
      maxw3i=0
      minw3i=0
      for j in range(0, len(phasew3)):
        if phasew3[j][1] > maxw3:
          maxw3 = phasew3[j][1]
          maxw3i = j
        if phasew3[j][1] < minw3:
          minw3 = phasew3[j][1]
          minw3i = j
      n = len(phasew3)
      rminphasew3 = phasew3[(minw3i+1)%n]
      lminphasew3 = phasew3[minw3i-1]
           
      rmaxphasew3 = phasew3[(maxw3i+1)%n]
      lmaxphasew3 = phasew3[maxw3i-1]

      [minp0,minp1,minp2] = wrapPhases(lminphasew3[0], phasew3[minw3i][0], rminphasew3[0])
      [maxp0,maxp1,maxp2] = wrapPhases(lmaxphasew3[0], phasew3[maxw3i][0], rmaxphasew3[0])
      
      #print('maximum by 3 points: '+str([maxp0,maxp1,maxp2]))
      #print('minimum by 3 points: '+str([minp0,minp1,minp2]))
      #print('--------------------')
      
      minp = getOptimal(minp0, lminphasew3[1], minp1, phasew3[minw3i][1], minp2, rminphasew3[1])
      maxp = getOptimal(maxp0, lmaxphasew3[1], maxp1, phasew3[maxw3i][1], maxp2, rmaxphasew3[1])
      
      minp = minp if minp < math.pi else minp-math.pi
      maxp = maxp if maxp < math.pi else maxp-math.pi


      newtasks.append(task(amp, minp, timeshift2w, 0, 'min'))
      newtasks.append(task(amp, maxp, timeshift2w, 0, 'max'))
      
      phasew3 = []

  return newtasks

#do the job

prefix='phases/' + default_prefix

phases_0 = []
for i in range(0, 6):
  phases_0.append(math.pi * i / 6)
  
def printtasks(tasks, inp):
  s=''
  amp=.0
  for i in range(0,len(tasks)):
    t = tasks[i]
    s+='('+f'{t.phase:.3f}'+','+f'{t.w3:.3f}'+'), '
    if i+1 == len(tasks) or tasks[i+1].amp != t.amp:
      print(inp+'.push(new pair[]{'+s+'});   '+'//amp='+t.amp+' tsw2='+f'{t.timeshift2w:.3f}')
      s=''

def plottasks(tasks, o):
  x = []
  g = []
  for i in range(0,len(tasks)):
    t = tasks[i]
    x=numpy.append(x,t.phase)
    g=numpy.append(g,t.w3)
    if i+1 == len(tasks) or tasks[i+1].amp != t.amp:
      if o == False:
        plt.plot(x,g)
      else:
        plt.plot(x,g,'o')
      x = []
      g = []

timeshift2w_0 = 49. #the first step


tasks = []

def genInitialTasks(amp, timeshift2w) :
  for phase in phases_0:
    tasks.append(task(amp, phase, timeshift2w, 0))

for amp in amps:
  genInitialTasks(amp, .0)
  
finaltasks = []

niter=1 #11

for iter in range(0, niter):
  print('----------------------------------------')

  run_tasks(tasks)

  printtasks(tasks,'1')

  newtasks = gentasks(tasks)

  run_tasks(newtasks)

  inject(newtasks, tasks)

  printtasks(tasks,'2')

  newtasks = gentasks(tasks)

  run_tasks(newtasks)

  inject(newtasks, tasks)

  printtasks(tasks,'3')

  #skips='skipPics=0 skip1D=0 skipSources=0 dynamic_save_interval=1 saveW3envelope=1 saveFieldEnvelope=1'
  #LIGHT FINAL
  #skips='skipPics=0 skip1D=0 skipSources=0 dynamic_save_interval=0 saveW3envelope=1 saveFieldEnvelope=1'
  if i == niter-1:
    prefix='phases/' + default_prefix_final
  else:
    prefix='phases/' + default_prefix
  finaltasks.append(genOptimalTasks(tasks))
  run_tasks(finaltasks[-1])

  printtasks(finaltasks[-1], 'finalpoints')
  #plottasks(tasks, False)
  #plottasks(finaltasks[-1], True)

  #generate tasks from finaltasks
  tasks = []
  if len(finaltasks) == 1: #just shift to first constant
    for i in range(0, int(len(finaltasks[-1])/2)):
      amp = finaltasks[-1][i*2].amp
      timeshift2w = finaltasks[-1][i*2].timeshift2w
      genInitialTasks(amp, timeshift2w + timeshift2w_0)
  else:
    top = 0
    top_1 = 0
    top_ts = 0
    top_1_ts = 0

    ft_1 = finaltasks[-1];
    for i in range(0, int(len(ft_1)/2)):
      amp = ft_1[i*2].amp
      #print('->XXX amp='+amp+' top='+f'{top:.3f}'+' top_ts='+f'{top_ts:.3f}'+' top_1='+f'{top_1:.3f}'+' top_1_ts='+f'{top_1_ts:.3f}')
      for fts in finaltasks:
        for j in range(0, int(len(fts)/2)):
          w3 = .5 * (fts[j*2].w3 + fts[j*2+1].w3)
          #print('+   amp='+fts[j*2].amp+' w3='+f'{w3:.3f}'+' ts='+f'{fts[j*2].timeshift2w:.3f}')
          if fts[j*2].amp == amp:
            if w3 > top:
              top = w3
              top_ts = fts[j*2].timeshift2w
      for fts in finaltasks:
        for j in range(0, int(len(fts)/2)):
          w3 = .5 * (fts[j*2].w3 + fts[j*2+1].w3)
          #print('-   amp='+amp+' w3='+f'{w3:.3f}'+' ts='+f'{fts[j*2].timeshift2w:.3f}')
          if fts[j*2].amp == amp:
            if w3 < top and w3  > top_1:
              top_1 = w3
              top_1_ts = fts[j*2].timeshift2w
      #print('<-XXX amp='+fts[j*2].amp+' top='+f'{top:.3f}'+' top_ts='+f'{top_ts:.3f}'+' top_1='+f'{top_1:.3f}'+' top_1_ts='+f'{top_1_ts:.3f}')
      ts = .5 * (top_ts + top_1_ts)
      genInitialTasks(amp, ts)
      
  #plt.show()


n=int(len(finaltasks))

for i in range(0,n):
	for t in finaltasks[i]:
		print(str(i)+':amp='+t.amp+',timeshift='+f'{t.timeshift2w:.3f}'+',ph='+str(t.minmax)+',w3='+f'{t.w3:.3f}')

prefix='phases/' + default_prefix_final
#uncomment this to get more data on the final step
#skips='skipPics=1 skip1D=1 skipSources=1 dynamic_save_interval=0 saveW3envelope=1 saveFieldEnvelope=1'

tasks=[]
fts=finaltasks[-1]
for i in range(0, int(len(fts)/2)):
	maxw3 = .5 * (fts[i*2].w3 + fts[i*2+1].w3)
	tmin = fts[i*2];
	tmax = fts[i*2+1];
	amp = tmax.amp
	
	for tt in finaltasks:
		for j in range(0, int(len(tt)/2)):
			w3 = .5 * (tt[j*2].w3 + tt[j*2+1].w3)
			if fts[j*2].amp == amp:
				if w3 > maxw3:
					maxw3 = w3
					tmin = tt[j*2]
					tmax = tt[j*2+1]
	tasks.append(task(tmin.amp, tmin.phase, tmin.timeshift2w, 0, tmin.minmax))
	tasks.append(task(tmax.amp, tmax.phase, tmax.timeshift2w, 0, tmax.minmax))

finaltasks.append(tasks)

run_tasks(tasks)

for tt in finaltasks:
	for t in tt:
		print('amp='+t.amp+',timeshift='+f'{t.timeshift2w:.3f}'+',ph='+str(t.minmax)+',w3='+f'{t.w3:.3f}')
	

for t in finaltasks[-1]:
  prefix = 'phases/' + default_prefix_final
  inpath = datapath(t.amp, t.phase, t.timeshift2w)
  prefix = default_prefix
  topath = datapath(t.amp, t.minmax, 'max')
  cmd = 'ln -s ' + inpath + ' ' + topath
  print(cmd)
  run(cmd)

for i in range(0, int(len(finaltasks[0])/2)):
  amp = finaltasks[0][i*2].amp
  xs=[]
  ys=[]
  for fts in finaltasks:
    for j in range(0, int(len(fts)/2)):
      if fts[j*2].amp == amp:
        w3 = .5 * (fts[j*2].w3 + fts[j*2+1].w3)
        xs.append(fts[j*2].timeshift2w)
        ys.append(w3)
  plt.plot(xs,ys,'o')

plt.show()

#print("all done")
