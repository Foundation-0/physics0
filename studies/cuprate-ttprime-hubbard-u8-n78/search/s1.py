"""spin-free run: s1.py tag 'seed expression' """
import sys;from sfprob import *
S_=lambda t:pickle.load(open(TMP+'/'+t+'.seeds','rb'))
tag=sys.argv[1];t=time.time();sd=eval(sys.argv[2]);sf_prepare(tag,sd)
if __name__=='__main__':
    p=sf_load(tag);P_,D_,rc,X,y=sf_solve(p,tol=float(os.environ.get('TOL','1e-4')),tlim=float(os.environ.get('CAP','60')),nth=int(os.environ.get('TH','6')))
    pickle.dump(dict(X=X,y=y,P=P_,D=D_,rc=rc,args=sys.argv[1:]),open(TMP+'/'+tag+'.sol','wb'))
    print('RESULT',tag,'bound P %.6f D %.6f'%(P_,D_),'rc',rc,'dens %.4f'%y[p.kn],'t %.0f'%(time.time()-t),sys.argv[2],flush=True)
