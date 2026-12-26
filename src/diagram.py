import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,Circle
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'mathtext.fontset':'stix'})
f,a=plt.subplots(figsize=(3.5,1.35))
f.subplots_adjust(0,0,1,1)
a.set(xlim=(0,350),ylim=(0,135));a.axis('off')
black='#192731';blue='#005982'
def txt(x,y,s,c=black):a.text(x,y,s,ha='center',va='center',color=c)
def wire(x,y,X,Y,c=black,arrow=True):
    a.annotate('',(X,Y),(x,y),arrowprops=dict(arrowstyle='-|>' if arrow else '-',color=c,lw=.9,shrinkA=0,shrinkB=0))
def box(x,y,w,h,s,c=black):
    a.add_patch(Rectangle((x,y),w,h,ec=c,fc='#edf5f8' if c==blue else '#f6f7f8',lw=.9));txt(x+w/2,y+h/2,s,c)
for x,s in [(46,'+'),(211,'−')]:
    a.add_patch(Circle((x,40),9,fc='white',ec=black,lw=.9));txt(x,40,s)
txt(13,40,r'$x_n$');wire(24,40,37,40);wire(55,40,72,40)
box(72,18,90,44,'First-order\nmodulator')
wire(162,40,202,40);txt(181,52,r'$q_n$')
wire(220,40,239,40)
box(239,18,69,44,r'$2(\cdot)-1$'+'\n'+r'$R_\lambda$')
wire(308,40,325,40);txt(337,40,r'$\hat f$')
box(60,93,119,31,'Dither generator',blue)
wire(179,108,211,108,blue,False);wire(211,108,211,49,blue)
wire(60,108,46,108,blue,False);wire(46,108,46,49,blue)
txt(31,79,r'$D_n$',blue);txt(227,79,r'$D_n$',blue)
txt(274,105,'Matched\nsubtraction',blue)
wire(117,1,117,18);txt(102,8,r'$Z$')
f.savefig('model.pdf',metadata={'CreationDate':None})
