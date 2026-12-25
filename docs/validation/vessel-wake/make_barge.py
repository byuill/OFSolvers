"""Feasibility: raked barge towed through still water in a rectangular channel."""
import sys, re; sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[3]))
from riprap_case import *; from rock_models import convex, stl
from pathlib import Path
case=Path(sys.argv[1]); V=.55; L,B,T=.6,.15,.05; W,h=.8,.15; X=3.
s=Settings(cell=.015,depth=h,height=.25,ranks=2)
z0=h-T; bow=.09
P=[[x,y,z] for y in (-B/2,B/2) for x,z in ((-L/2,z0),(L/2-bow,z0),(L/2,h+.045),(-L/2,h+.045),(L/2,h-.01))]
v,f=convex(np.array(P)+[.55,W/2+.0011,.0007])
bodies=body_dictionary(['hull'],500,{'bed':((0,0,-1),(0,0,0))},s)
bodies=bodies.replace('    fullyCoupledBody;',f'    prescribedTransBody {{ velocity ({V} 0 0); }}').replace('updateTorque true','updateTorque false')
zero={p:'type zeroGradient;' for p in ('walls','top')}
ko=lambda v,w:{'walls':f'type {w}; value uniform {v};','top':f'type inletOutlet; inletValue uniform {v}; value uniform {v};'}
write(case,{**common(s),'constant/triSurface/hull.stl':stl('hull',v,f),'constant/HFDIBDEMDict':bodies,
 'constant/hRef':foam('hRef',f'dimensions [0 1 0 0 0 0 0];\nvalue {h};','uniformDimensionedScalarField'),
 'constant/transportProperties':foam('transportProperties','phases (water air);\nwater { transportModel Newtonian; nu 1e-6; rho 1000; }\nair { transportModel Newtonian; nu 1.48e-5; rho 1; }\nsigma 0.07;'),
 'constant/turbulenceProperties':foam('turbulenceProperties','simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }'),
 'system/blockMeshDict':block_mesh((0,0,0),(X,W,s.height),(200,54,20),dict(walls=('wall',('x0','x1','y0','y1','z0')),top=('patch',('z1',))),(.18,4,2)),
 'system/setFieldsDict':foam('setFieldsDict',f'defaultFieldValues ( volScalarFieldValue alpha.water 0 );\nregions ( boxToCell {{ box (-1 -1 -1) (10 10 {h}); fieldValues ( volScalarFieldValue alpha.water 1 ); }} );'),
 'system/fvOptions':foam('fvOptions',''),
 'system/controlDict':control('interHFDIBFoam',2.7,1e-3,.1,'yes',.6).replace('maxDeltaT 0.001','maxDeltaT 0.005'),
 '0/U':field('U','[0 1 -1 0 0 0 0]','(0 0 0)',{'walls':'type noSlip;','top':'type pressureInletOutletVelocity; value uniform (0 0 0);'},'volVectorField'),
 '0/alpha.water':field('alpha.water','[0 0 0 0 0 0 0]',0,{'walls':'type zeroGradient;','top':'type inletOutlet; inletValue uniform 0; value uniform 0;'}),
 '0/p_rgh':field('p_rgh','[1 -1 -2 0 0 0 0]',0,{'walls':'type fixedFluxPressure; value uniform 0;','top':'type totalPressure; p0 uniform 0; value uniform 0;'}),
 '0/k':field('k','[0 2 -2 0 0 0 0]',1e-4,ko(1e-4,'kqRWallFunction')),'0/omega':field('omega','[0 0 -1 0 0 0 0]',5,ko(5,'omegaWallFunction')),
 '0/nut':field('nut','[0 2 -1 0 0 0 0]',0,{'walls':'type nutkWallFunction; value uniform 0;','top':'type calculated; value uniform 0;'}),
 '0/f':field('f','[1 -2 -2 0 0 0 0]','(0 0 0)',zero,'volVectorField'),'0/lambda':field('lambda','[0 0 0 0 0 0 0]',0,zero)})
