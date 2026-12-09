from flint import arb as A,ctx
ctx.prec=90
def test(x,z,r,N=1024):
    S=A(0)
    for j in range(N):
        a=A(j)/(2*N);b=1-A(j+1)/(2*N)
        m=a*a/(a+r*(1-a));n=b*b/(b+r*(1-b))
        if z is None:term=1/(n*(1+x*m))
        else:term=1/(((1+(m+n)*x)/(1+x)).min((1+(m+n)*z)/(1+z))+m*n*x*x/(1+x))
        S+=term**5
    return S/N
def split(x,z,depth=0):
    r=A(1).min(z/16)
    if test(x,z,r)<1:return 1
    if depth>=16:
        assert test(x,z,r,8192)<1,(x,z,r,test(x,z,r,8192))
        return 1
    mid=(x+z)/2
    return split(x,mid,depth+1)+split(mid,z,depth+1)
if __name__=='__main__':
    assert test(A(128),None,A(1))<1
    print('PASS high-frequency envelope convolution:',split(A('.3'),A(128)))
