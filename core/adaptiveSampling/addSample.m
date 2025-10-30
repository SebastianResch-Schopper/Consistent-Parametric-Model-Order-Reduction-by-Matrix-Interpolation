function [Kr,Dr,Mr,Fr,Gr,Vr] = addSample(s, modelFun, MORmethod, r)

%--% Input
% s: new sample point (row vector)
% modelFun: function handle to model
% MORmethod: string, whether modal truncation with dominance (MT_dominance) 
% or first r smallest modes (MT_smallestAbs) is used
% r: reduced size

%--% Output
% Kr, Dr, Mr, Fr, Gr, Vr: reduced stiffness, damping, mass, input, output
% matrix and reduced basis

%% compute FOM

[K,D,M,F,G] = modelFun(s);

%% compute ROM

if strcmp(MORmethod, 'MT_dominance')

    [Kr,Dr,Mr,Fr,Gr,Vr] = MT_dominance(K, D, M, F, G, r);

elseif strcmp(MORmethod, 'MT_smallestAbs')

    [Kr,Dr,Mr,Fr,Gr,Vr] = MT_smallestAbs(K, D, M, F, G, r);
    
else

    error('required MOR method not implemented')

end

