"""
PDIM distributes N Points on the surface of a D-DIMensions unit sphere
by an energetic potential of repulsion function E.
The Least-Squares approximation algorithm is used to
minimize the energy function (E) of the system.

Reference:
D. A. Kottwitz. The Densest Packing of Equal Circles on a Sphere.
Acta Cryst. (1991). A47, 158-165

Required libraries: scipy and numpy.

Default example:
For 10 points in 3 dimensions with 10 cycles and energy gradient tolerance of 1e-3 using the classical minimization method:

Usage:
python PDIM.py -p 10 -d 3 -c 10 -t 0.001 -m classical -o n -s exp

Same example using 4 processors in the minimization:
python PDIM.py -p 10 -d 3 -c 10 -t 0.001 -m classical -o n -s exp -i spiral -n 4

-p: number of points. Integer number
-d: number of dimensions. Integer number
-c: number of cycles. Integer number
-t: energy gradient tolerance. Float number
-m: minimization method (classical or mirrored). String
-o: output points during minimization (y or n). String
-s: s increment (sum or exp). String
-i: initial points placement method (spiral or random). String
-n: number of processors used in the minimization (default 1). Integer number

Printed variables:
- Initial/Final Points: coordinates of the points
- Mdist: minimal Euclidean distance of the system
- Mangle: minimal angle of the system
- Energy: energy of the system*

*: compare the energies only from its correspondent cycle

Tricks:
- The best solution is when s tends to infinity,
  however, you must start from a small value.
  This script considers s equals the number of dimensions - 2
  incremented by N every cycle -c;
- The accuracy of the minimization is directly depends on both
  (i) the energy gradient tolerance (-t) of the gradient (dE) and
  (ii) the number of cycles (-c);
- If you are satisfied with the minimized codes (See Mdist and Mangle), you can
  stop the script by typing Ctrl+C to return the last minimized points
- Sometimes the minimal energy is not reached probably due
  a large number of points, unfortunately
- When using the mirrored minimization method, think about symmetry
- With -n X, the points are minimized in X processors. It is efficient when
  asking for many points in high dimentions. For few points (< 50)
  using a single processor can be faster

Author: Antoniel A. S. Gomes (antonielaugusto@gmail.com)
"""

import os
import sys
import time
import getopt
import signal
import itertools
import multiprocessing
import numpy as np
from scipy.optimize import minimize

###AI BLOCK
#Functions used by the worker processes (parallel minimization)###
#They are defined at the top level and receive everything they need as
#arguments, so that every worker process can import them. On Windows and
#macOS each worker re-imports this file: the main program is therefore
#protected by "if __name__ == '__main__':" below.

#Worker processes ignore Ctrl+C: the main process handles it and stops them
def worker_init():
    signal.signal(signal.SIGINT, signal.SIG_IGN)
###AI BLOCK

#Mirror a vector (same as mirror() in the main program)
def mirror_vector(v, ndim):
    vneg=[]
    for i in range(ndim):
        if (v[i] == 0.0): vneg.append(v[i])
        else: vneg.append(v[i]*-1.0)
    return np.array(vneg)

#Local minimization of one point, with all the other points fixed
#task = (index of the point, positions of all the points, s, initialdist, mtype, npoints, ndim)
#Returns ('ok', new position) or ('overflow', None)
def minimize_point(task):
    curr, pts, s, initialdist, mtype, npoints, ndim = task
    #Points seen by the objective function (classical or mirrored)
    if mtype == 'mirrored':
        tcodes = []
        for i in range(npoints):
            tcodes.append(pts[i])
        for i in range(npoints):
            tcodes.append(mirror_vector(pts[i], ndim))
    else:
        tcodes = pts
    overflow = []
    #Objective function: energy between this point and all the other points
    def obj(x):
        di = []
        for i in range(len(pts)):
            if i != curr:
                d = np.linalg.norm(x-np.array(tcodes[i]))
                di.append(d)
        try:
            e = np.sum( ( initialdist / np.array(di) )**s )
        except OverflowError:
            overflow.append(True)
            e = np.inf
        return e
    #Jacobian by forward differences, as in the original script
    #(np.asarray instead of np.asfarray, removed in NumPy 2.0; a 1-D gradient,
    #required by recent SciPy versions)
    def jacobian(x):
        x0 = np.asarray(x, dtype=float)
        f0 = np.atleast_2d(obj(x0))
        jac = np.zeros([len(x0), len(f0)])
        dx = np.zeros(len(x0))
        for i in range(len(x0)):
            dx[i] = np.sqrt(np.finfo(float).eps)
            jac[i] = (obj(x0+dx) - f0)/(np.sqrt(np.finfo(float).eps))
            dx[i] = 0.0
        return jac.transpose()[0]
    #Constraints to obtain solutions with unit vectors only
    def unit(x):
        return np.linalg.norm(x) - 1.0
    cons = {'type':'eq', 'fun': unit}
    #Bounds to limit the solutions from -1 to 1
    bounds = tuple([(-1., 1.) for i in range(ndim)])
    #Local minimization
    sol = minimize(obj, np.array(pts[curr]), method='SLSQP', constraints=cons, jac=jacobian, args=(), bounds=bounds, options={'ftol': 1e-5, 'disp': False, 'maxiter': 10000})
    if overflow:
        return ('overflow', None)
    return ('ok', sol.x)

if __name__ == '__main__':

    print(__doc__)
    start = time.time()

    #If no parameters are given
    if not sys.argv[1:]:
        print('Input error:\nNo input parameters')
        print('\nPlease, give at least one of the parameters below:')
        print('\n-p: number of points. Integer number\n-d: number of dimensions. Integer number')
        print('-c: number of cycles. Integer number\n-t: energy gradient tolerance. Float number')
        print('-m: minimization method (classical or mirrored). String')
        print('-o: print points every step (y = yes and n = no). String')
        print('-s: increment s by 1 (sum) or a power of 2 (exp). String')
        print('\nStandard usage: python PDIM.py -p 10 -d 3 -c 10 -t 0.001 -m classical -o n -s exp')
        print('\nNot clear enough? Read the documentation above! :)')
        sys.exit()

    #Read inputs
    variables, arguments = getopt.getopt(sys.argv[1:], 'p:d:c:t:m:o:s:i:n:', ['--npoints', '--ndimensions','--ncycles','--tolerance','--minimization','--output','--sincrement','--initialpoints','--nprocessors'])
    for var, arg in variables:
        if var in ('-p', '--npoints'):
            npoints = int(arg)
        elif var in ('-d', '--ndimensions'):
            ndim = int(arg)
        elif var in ('-c', '--ncycles'):
            ncycles = int(arg)
        elif var in ('-t', '--tolerance'):
            tol = float(arg)
        elif var in ('-m', '--minimization'):
            mtype = str(arg)
        elif var in ('-o', '--output'):
            outfiles = str(arg)
        elif var in ('-s', '--sincrement'):
            sincr = str(arg)
        elif var in ('-i', '--initialpoints'):
            initp = str(arg)
        elif var in ('-n', '--nprocessors'):
            nproc = int(arg)

    #Try inputs. If not defined, set defaults
    try: npoints
    except NameError: npoints=None
    if npoints is None: npoints=int(10)
    if npoints < 1:
        print('Input error:\nThe number of points (-p) must be a positive integer number greater than 1')
        sys.exit()
    try: ndim
    except NameError: ndim=None
    if ndim is None: ndim=int(3)
    if ndim < 2:
        print('Input error:\nThe number of dimensions (-d) must be a positive integer number greater than 1')
        sys.exit()
    try: ncycles
    except NameError: ncycles=None
    if ncycles is None: ncycles=int(10)
    if ncycles < 1:
        print('Input error:\nThe number of points (-p) must be a positive integer number greater than 0')
        sys.exit()
    try: tol
    except NameError: tol=None
    if tol is None: tol=float(0.001)
    if tol < 0:
        print('Input error:\nThe energy gradient tolerance (-t) must be a positive integer number')
        sys.exit()
    try: mtype
    except NameError: mtype=None
    if mtype is None: mtype=str('classical')
    elif mtype not in ('classical', 'mirrored'):
        print('Input error:\nUnrecognized parameter for -m: '+str(mtype))
        print('Please select one of the two minimization methods (-m) available:')
        print('\t1) classical: minimize each point in the system\n\t2) mirrored: minimize half of the points in the system, mirroring the other half')
        sys.exit()
    try: outfiles
    except NameError: outfiles=None
    if outfiles is None: outfiles=str('n')
    elif outfiles not in ('y', 'n'):
        print('Input error:\nUnrecognized parameter for -o: '+str(outfiles))
        print('Please select one of the two output options:')
        print('\t1) y: print points every minimization step\n\t2) n: do not print points every minimization step, only initial (start.txt) and final points (points.txt)')
        sys.exit()
    try: sincr
    except NameError: sincr=None
    if sincr is None: sincr=str('exp')
    elif sincr not in ('sum', 'exp'):
        print('Input error:\nUnrecognized parameter for -s: '+str(sincr))
        print('Please select one of the two output options:')
        print('\t1) sum: increment s by 1 after every minimization step (s = s + 1)\n\t2) exp: increment s by power of 2 after every minimization step (s = s^2)')
        sys.exit()
    try: initp
    except NameError: initp=None
    if initp is None: initp=str('spiral')
    elif initp not in ('spiral', 'random'):
        print('Input error:\nUnrecognized parameter for -i: '+str(initp))
        print('Please select one of the two output options:')
        print('\t1) random: initial points are placed randomly\n\t2) spiral: initial points are placed using a spiral methods (more efficient)')
        sys.exit()
    try: nproc
    except NameError: nproc=None
    if nproc is None: nproc=int(1)
    if nproc < 1:
        print('Input error:\nThe number of processors (-n) must be a positive integer number greater than 0')
        sys.exit()
    ncpu = os.cpu_count()
    if (ncpu is not None) and (nproc > ncpu):
        print('Warning: '+str(nproc)+' processors requested (-n), but this computer has '+str(ncpu))
        print('Choose an integer number equals of lower than your computer can handle')
        sys.exit()

    #Test if the number of points is odd
    if mtype == 'mirrored':
        if (npoints % 2) != 0:
            print('Input error:\nThe number of points (-p) is an odd number: '+str(npoints))
            print('Tip: When using the mirrored minimization method, ask for an even number of points')
            sys.exit()

    ###Functions###

    #Mirror a vector
    def mirror(v):
        vneg=[]
        for i in range(ndim):
            if (v[i] == 0.0): vneg.append(v[i])
            else: vneg.append(v[i]*-1.0)
        return np.array(vneg)

    #Minimal distance of a list of points
    def mdist(x):
        di = []
        for i,j in itertools.combinations(x, 2):
            di.append(np.linalg.norm(np.array(i)-np.array(j)))
        return np.min(di)

    #Minimal angle of a list of points
    def mangle(x):
        angles = []
        for i,j in itertools.combinations(codes, 2):
            angles.append(np.arccos(np.clip(np.dot(i, j), -1.0, 1.0)))
        return np.degrees(np.min(angles))

    #Energy of list of points (global energy)
    def ener(x):
        di = []
        for i,j in itertools.combinations(x, 2):
            di.append(np.linalg.norm(np.array(i)-np.array(j)))
        E = np.sum( ( initialdist / np.array(di) )**s )
        return E

    #Elapsed time
    def elapsed(x):
        end = x - start
        if end < 60.0:
            print('\nElapsed time: '+str(round(end,2))+' seconds')
        elif (end > 60.0) and (end < 3600):
            min = int(end / 60.0)
            sec = (end -(60. * float(min)))
            print('\nElapsed time: '+str(round(min,2))+' minutes'+' and '+str(round(sec,2))+' seconds')
        else:
            hours = int(end / 3600.)
            min = ((end / 3600.) - float(hours)) * 60
            print('\nElapsed time: '+str(round(hours,2))+' hours'+' and '+str(round(min,2))+' minutes')

    #Worker processes (created later only if -nproc is greater than 1)
    pool = None

    #If stopped, save the last minimized codes
    def keyboardInterruptHandler(signal, frame):
        #Stop the worker processes
        if pool is not None:
            try: pool.terminate()
            except Exception: pass
        print('\n\tMinimization has stopped!\n')
        print('Last Mdist:  '+str(mdist(codes)))
        print('Last Mangle: '+str(mangle(codes)))
        print('Last Energy: '+str(Ef))
        print('\n\tLast Points:\n')
        for i in codes:
            print(' '.join(map(str, i)))
        with open('points.txt', 'w') as f:
            for item in codes:
                f.write(str(' '.join(map(str, item)))+'\n')
        elapsed(time.time())
        sys.exit()

    signal.signal(signal.SIGINT, keyboardInterruptHandler)

    #Energy of the pairs that involve at least one of the moved points.
    #When only these points move, all the other pairs keep their energy, so
    #comparing this partial energy before and after the move gives the same
    #decision as comparing the energy of the whole system, much faster
    def local_energy(pts, moved):
        others = np.ones(len(pts), dtype=bool)
        others[moved] = False
        e = 0.0
        for a in moved:
            d = np.linalg.norm(pts[others] - pts[a], axis=1)
            e = e + np.sum( ( initialdist / d )**s )
        for a, b in itertools.combinations(moved, 2):
            e = e + ( initialdist / np.linalg.norm(pts[a] - pts[b]) )**s
        return e

    #Minimization function
    #The points are minimized in batches. The points of a batch are minimized
    #at the same time by the nproc processors, each one with all the other
    #points fixed at their current positions. Then, as in the original method,
    #each new position is accepted only if it decreases the energy.
    #Batch size: 4 points per processor, so that a processor that finishes
    #early takes the next point instead of waiting (the minimization time
    #varies a lot from point to point), but at most 10% of the points, so
    #that few points move at the same time (at least nproc points).
    #With nproc = 1 each batch has a single point: the original method.
    def minimization(list):
        if nproc == 1:
            batchsize = 1
        else:
            batchsize = max(nproc, min(4 * nproc, npoints // 10))
        nbatches = int(np.ceil(npoints / float(batchsize)))
        for b in range(nbatches):
            #Points of this batch, spread over the list: b, b+nbatches, b+2*nbatches, ...
            #(neighbouring points of the spiral are not minimized at the same time)
            batch = [i for i in range(b, npoints, nbatches)]
            pts = np.array(list)
            tasks = [(i, pts, s, initialdist, mtype, npoints, ndim) for i in batch]
            #Local minimizations: in the worker processes, or here if nproc = 1
            if pool is None:
                results = [minimize_point(task) for task in tasks]
            else:
                results = pool.map(minimize_point, tasks, chunksize=1)
            #Accept the new positions one by one
            for i, (status, x) in zip(batch, results):
                #Preventing errors
                #If the function fails, stop minimization
                #Usually, this happens due to the function's exhaustiveness
                if status == 'overflow':
                    print('\n\tFunction overflow!')
                    keyboardInterruptHandler(1.,1.)
                if (np.isnan(x).any() ==  True):
                    print('\n\tNaN value found!')
                    keyboardInterruptHandler(1.,1.)
                elif (np.around(np.linalg.norm(x)) != 1.0):
                    print('\n\tPoint jumpped out the sphere!')
                    keyboardInterruptHandler(1.,1.)
                #Points moved by this solution
                moved = [i]
                if mtype == 'mirrored': moved.append(i+npoints)
                old = np.array(list)
                new = old.copy()
                new[i] = x
                if mtype == 'mirrored': new[i+npoints] = mirror(x)
                #Global minimization: accept the new codes only if the energy is decreased
                if local_energy(new, moved) < local_energy(old, moved):
                    list[i] = x
                    if mtype == 'mirrored': list[i+npoints] = mirror(x)
        return list

    ###Initiation###

    #If mirrored is selected, process only half of the points
    if mtype == 'mirrored':
        npoints = int(npoints/2)

    #Prevent s to be equal to zero
    if ndim < 3:
        s=int(ndim - 1)
    else:
        s=int(ndim - 2)

    #AI BLOCK
    #Generate the initial points with the generalized Fibonacci spiral
    #(near-uniform, equal-area spiral on the unit sphere in ndim dimensions)
    #Point k (k = 0 ... total-1) is built from ndim-1 hyperspherical angles:
    #  x1 = cos(t1), x2 = sin(t1)cos(t2), ..., xN = sin(t1)...sin(tN-1)
    #  t1:    from u1 = (k + 0.5)/total, which steps evenly from one pole to the other
    #  tj:    from uj = frac(k*aj), with aj = sqrt(2), sqrt(3), sqrt(5), ... (j = 2 ... N-2)
    #  tN-1:  2*pi*frac(k*(sqrt(5)-1)/2), the golden angle of the 3D Fibonacci sphere
    #Each tj (j < N-1) is the inverse of the cumulative sin^m area (m = ndim-1-j),
    #so equal steps in uj cover equal areas of the sphere.
    #In 3D this is exactly the Fibonacci sphere; in 2D it is a regular polygon.
    #Mirrored method: the spiral is built for 2*npoints points and only the first
    #half (one hemisphere, x1 > 0) is kept; the mirrored points fill the other half.

    #Angle t in [0, pi] whose share of the sin^m area from 0 to t equals u
    def inverse_sin_cdf(u, m):
        if m == 0:
            return np.pi * u
        if m == 1:
            return np.arccos(1.0 - 2.0 * u)
        t = np.linspace(0.0, np.pi, 4097)
        f = np.sin(t)**m
        cdf = np.concatenate(([0.0], np.cumsum((f[1:] + f[:-1]) / 2.0 * np.diff(t))))
        cdf /= cdf[-1]
        return np.interp(u, cdf, t)

    #Spiral of total points on the unit sphere in ndim dimensions
    def spiral(total, ndim):
        k = np.arange(total)
        if ndim == 2:
            t = 2.0 * np.pi * k / total
            return np.column_stack((np.cos(t), np.sin(t)))
        primes = []
        p = 2
        while len(primes) < ndim - 3:
            if all(p % q for q in primes):
                primes.append(p)
            p = p + 1
        alphas = [np.sqrt(q) % 1.0 for q in primes] + [(np.sqrt(5.0) - 1.0) / 2.0]
        u = [(k + 0.5) / total] + [(k * a) % 1.0 for a in alphas]
        pts = np.zeros((total, ndim))
        sines = np.ones(total)
        for j in range(ndim - 1):
            if j < ndim - 2:
                t = inverse_sin_cdf(u[j], ndim - 2 - j)
            else:
                t = 2.0 * np.pi * u[j]
            pts[:, j] = sines * np.cos(t)
            sines = sines * np.sin(t)
        pts[:, ndim - 1] = sines
        return pts / np.linalg.norm(pts, axis=1, keepdims=True)

    if mtype == 'mirrored':
        total = 2 * npoints
    else:
        total = npoints

    #Generate the points randomly or as a spiral
    codes = []
    if initp == 'random':
        for i in range(npoints):
            vec = np.random.randn(1,ndim)
            vec /= np.linalg.norm(vec,axis=1)
            codes.append(vec[0])
    else:
        for vec in spiral(total, ndim)[:npoints]:
            codes.append(np.array(vec))
####AI BLOCK

    #Add the mirrored points to codes
    if mtype == 'mirrored':
        for i in range(npoints):
            codes.append(mirror(codes[i]))

    #Print parameters
    print('\t# Start #')
    print('\n\tInitial parameters:\n')
    print('Number of points:          '+str(len(codes)))
    print('Number of dimensions:      '+str(ndim))
    print('Number of cycles:          '+str(ncycles))
    print('Energy gradient tolerance: '+str(tol))
    print('Minimization method:       '+str(mtype))
    print('Output:                    '+str(outfiles))
    print('s increment:               '+str(sincr))
    print('Initial points placement:  '+str(initp))
    print('Number of processors:      '+str(nproc))
    print('\n\tInitial Points:\n')

    #Print the initial codes
    for i in codes:
        print(' '.join(map(str, i)))

    initialdist = mdist(codes)
    print('\nMdist:  '+str(mdist(codes)))
    print('Mangle: '+str(mangle(codes)))
    print('Energy: '+str(ener(codes)))

    #Write the initial codes to a file
    with open('start.txt', 'w') as f:
        for item in codes:
            f.write(str(' '.join(map(str, item)))+'\n')

    #Initial input variables
    Ef = ener(codes) #Energy of the initial codes

    step = 0 #Step number

    #Start the worker processes (no more processes than points to minimize)
    if nproc > 1:
        pool = multiprocessing.Pool(processes=min(nproc, npoints), initializer=worker_init)

    #Minimization cycle
    for cycle in range(ncycles):
        print('\n\tCycle '+str(cycle+1)+' (s = '+str(s)+')')
        dE = np.inf #Initial energy to infinty
        initialdist = mdist(codes) #Initial mdist
        #Minimize until reaching the desired gradient
        while (dE > tol):
            step = step + 1
            Ei = ener(codes)
            #Temporary codes. A necessary trick to update lists in Python
            tcodes = []
            [tcodes.append(x) for x in codes]
            #Minimize the codes
            mcodes = minimization(tcodes)
            #Energy of the minimized codes
            Ef = ener(mcodes)
            #Energy variation after minimization
            dE = abs(Ef - Ei)
            #Print parameters
            print('\n\tStep '+str(step))
            print('Mdist:  '+str(mdist(mcodes)))
            print('Mangle: '+str(mangle(mcodes)))
            print('Energy: '+str(Ef))
            #Update codes
            codes = []
            [codes.append(x) for x in mcodes]
            #Write the new codes to a file
            if outfiles == 'y':
                    with open('step_%s.txt' % step, 'w') as f:
                        for item in codes:
                            f.write(str(' '.join(map(str, item)))+'\n')
        #Play with the increment of s
        if sincr == 'sum':
            s = s + 1
        elif sincr == 'exp':
            s = s * 2

    ###Termination###

    #Stop the worker processes
    if pool is not None:
        pool.close()
        pool.join()

    #Print variables
    print('\n\t# Termination #\n')
    print('Final Mdist:  '+str(mdist(codes)))
    print('Final Mangle: '+str(mangle(codes)))
    print('Final Energy: '+str(Ef))
    print('\n\tFinal Points:\n')

    #Print the final codes
    for i in codes:
        print(' '.join(map(str, i)))

    #Save the final codes
    with open('points.txt', 'w') as f:
        for item in codes:
            f.write(str(' '.join(map(str, item)))+'\n')

    # Time elapsed
    elapsed(time.time())
    sys.exit()
