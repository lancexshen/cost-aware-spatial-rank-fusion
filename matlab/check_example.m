function check_example()
% Verify six strategy columns on one included network against the archived counts.
root=fileparts(fileparts(mfilename('fullpath')));
ids=[1 12 13 298 923 4095];
[phi,labels]=run_grid(fullfile(root,'data','synthetic','BA_circular.mat'),1,ids,false);
ref=load(fullfile(root,'data','effects','BA_circular.mat'),'phi');
key=readtable(fullfile(root,'data','strategy_labels.csv'),'TextType','string');
assert(isequal(labels(:),reshape(key.Strategy(ids),[],1)));
assert(isequal(phi,double(squeeze(ref.phi(1,:,:,ids)))));
disp('Verified 726 outcome counts for BA circular, R = 0.005.')
end
