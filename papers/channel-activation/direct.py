from verify import *
import numpy as np
pauli=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
P=[np.kron(A,B) for A,B in product(pauli,repeat=2)]
d=np.diag(D);p=d/112
L=np.vstack([np.sqrt(p[i])*P[i] for i in indices])
T=np.block([[C20[j][i]*P[j]@P[i]/20/np.sqrt(d[i]*d[j]) for i in indices] for j in indices])
def J(Y):
    return np.array([[W5[j][i]*np.trace(P[i]@P[j]@Y)/20/np.sqrt(d[i]*d[j]) for i in indices] for j in indices])
def adj(A):return A.T.conj()
def check(A,B):assert np.linalg.norm(A-B)<1e-11
check(adj(T),T);check(T@L,L);check(J(np.eye(4)),np.eye(16))
for a in P:
    check(adj(J(a)),J(a))
    check(T@np.kron(np.eye(16),a)@L,np.kron(J(a),np.eye(4))@L)
    check(adj(L)@np.kron(np.eye(16),a)@L,adj(L)@np.kron(J(a),np.eye(4))@L)
    out=sum(P[i]@a@P[i]/6 for i in special)
    sim=sum(np.trace(P[j]@P[i]@a)*(P[j]@P[i]).T/24 for i,j in product(special,repeat=2))
    check(sim,out.T)
def basis(i,k):
    return np.kron(P[i].T.flatten()/2,P[i][:,k]).reshape(4,4,4)
Q1=np.stack([basis(i,k).flatten() for i,k in product(sorted(special),range(4))],axis=1)
Q2=np.stack([basis(i,k).swapaxes(1,2).flatten() for i,k in product(sorted(special),range(4))],axis=1)
check(adj(Q1)@Q2,np.kron(np.array(S)[sorted(special)][:,sorted(special)]/4,np.eye(4)))
print("Physical Pauli implementation checked. Spectral norm T =",np.linalg.norm(T,ord=2))
print("Mass =",sum(p[i] for i in special),"extension bound =",np.linalg.eigvalsh(Q1@adj(Q1)+Q2@adj(Q2))[-1]/2)
