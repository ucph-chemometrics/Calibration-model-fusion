%% Prepare data
clear
load testdata
MyOpt = clusterfunc('options'); % Default options


%% Prepreprocess
Sy = preprocess('default','mean center');% Preprocessing of Y
% Preprocessing of X
Sx(1) = preprocess('default','snv');
Sx(2) = preprocess('default','mean center');

% I could add even more and then, we would test which of the
% preprocessing is better
% Sx2(1) = preprocess('default','msc');
% Sx2(2) = preprocess('default','mean center');
% Sx3(1) = preprocess('default','derivative');
% Sx3(2) = preprocess('default','mean center');

%MyOpt.Preprocess{1}={Sx Sx2 Sx3};
MyOpt.Preprocess{1}={Sx};
MyOpt.Preprocess{2}=Sy;



%% Run the thing
[RMSE,merged,other,Ypred, PreproUsed,Models,bias] = ...
    clusterfunc(xc,yc,[],[],MyOpt);
