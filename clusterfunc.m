function [RMSE,merged,other,Ypred,PreproUsed,Models,bias] = clusterfunc(X,Y,Xtst,Ytst,options);

%CLUSTERFUNC for merging calibration models, version 6 fixed bias to be mean rather than sum
%
% Clustering For UNiting Classes
%
% INPUT
% X               Data set given as a dataset object with a least one class
%                 variable
% Y               Response variable/matrix
% Xtst            Test data X
% Ytst            Test data Y
%
% OUTPUT
% RMSE            First column is RMSECV and possible second one RMSEP
% merged
% other           Contains field .Classes that provides information on
%                 which classes are merged at the various stages of the
%                 clustering.
% Ypred           A struct containing one field called .crossval which
%                 contains the crossvalidated predictions of all calibration 
%                 samples. The i'th column is from the case where there are
%                 i calibration models; hence where the samples have been
%                 gathered into i clusters. If there is a testset given,
%                 there will be a similar set of predictions in .testset
% PreproUsed      Contains indicators telling which preprocessing was used
%                 on the different models. 
% Models          A cell containing the actual PLS models including the data 
%                 used. If you want to load e.g. the third model from the 
%                 level where the models are merged into five groups, just do 
%
%                 >> mymodel = Models{5}{3}{1};
%                 >> X = Models{5}{3}{2};
%                 >> y = Models{5}{3}{3};
%
%                 and then you can load that model and data into the PLS 
%                 interface.
%                 If you gave a test set then these are also available as
%                 >> Xtest = Models{5}{3}{4};
%                 >> ytest = Models{5}{3}{5};
%
% bias            If you have a test set, you will also get the bias for
%                 each class. Column F of bias holds the bias for the
%                 models clustered into F models.
%
% Options         Type MyOpt = clusterfunc('options') for default settings
%
% The option contains the following fields
% WhichClass      The number of the class variable indicating the class to
%                 use for clustering (1 if there is only one class variable)
% DAClass         If you are doing classification rather than regression,
%                 then DAClass indicate which class is to be classified
% WhichY          The number of the Y variable to use (only PLS1 supported
%                 currently)
% MaxLV           Maximal number of components
% RegressionMethod Default is 'sim' - see crossval help
% Preprocess      1 % means centering both X and y. See help crossval for
%                 more details. The preprocessing will be input into
%                 regression method options as well as crossvalidation
%                 options. 
%
%                 More details. If you want to specify X and Y
%                 preprocessing separately you can do like this:
%                 Define Y as meancentering: Sy = preprocess('default','mean center');
%                 Define X as autoscaling: Sx = preprocess('default','autoscale');
%                 MyOpt.Preprocess{1}=Sx;
%                 MyOpt.Preprocess{2}=Sy;
%                 
%                 More details. If you want more than one prepossing of X
%                 add it as a struct
%                 Define Y as meancentering: Sy = preprocess('default','mean center');
%                 Define X as first SNV and then center. 
%
%                 Preprocessing of X - SNV and mean centering
%                 Sx1(1) = preprocess('default','snv');
%                 Sx1(2) = preprocess('default','mean center');
% 
%                 And if you want, you can add more of those. Then at each
%                 step - for each model - all possible preprocessings are
%                 done and the best one chosen at that particular step
% 
%                 Second preprocessing of X to try
%                 Sx2(1) = preprocess('default','msc');
%                 Sx2(2) = preprocess('default','mean center');
%                 Second preprocessing of X to try
%                 Sx3(1) = preprocess('default','mean center');
%
%                 MyOpt.Preprocess{1}={Sx1 Sx2 Sx3};
%                 MyOpt.Preprocess{2}=Sy;
%
% MethodOptions   for pls use PLSopt = pls('options'). These options will
%                 be inoput to CrossValOpt.rmoptions
% CrossValOpt     Options for crossvalidation. Default options are CVopt =
%                 crossval('options');
% CrossvalMethod  Default is {vet 10} meaning Venetian blinds with ten
%                 segments. See cvi at
%                              >> doc crossval
%                 for more details.
%
% IO [RMSE,merged,other,Ypred,PreproUsed,Models] = clusterfunc(X,Y,Xtst,Ytst,options);
% 
%     if you have no test data then run clusterfunc(X,Y,[],[],options);

disp(' ')
if nargin == 0; X = 'io'; end
varargin{1} = X;

DoDA = false;
try isempty(Y); % Then we assume a class variable and PLSDA
    DoDA = true;
end
Models = {};
if ischar(varargin{1});
    options = [];
    
    options.display = 'off';
    options.WhichClass = 1;
    options.DAClass = 2;
    options.WhichY = 1;
    options.MaxLV = 8;
    % See doc preprocess for help on settings here
    sx = preprocess('default','mean center');
    sy = preprocess('default','mean center');
    options.Preprocess = {sx sy};
    options.CrossvalOpt = crossval('options');
    options.CrossvalOpt.plots = 'off';
    options.CrossvalOpt.display = 'off';
    options.CrossvalMethod = {'vet' 10};
    if DoDA
        options.RegressionMethod = 'sim';
        options.MethodOptions = pls('options');
        options.CrossvalOpt.discrim='yes';
    else
        options.RegressionMethod = 'sim';
        options.MethodOptions = pls('options');
        options.CrossvalOpt.discrim='no';
    end
    
    if nargout==0; evriio(mfilename,varargin{1},options);
    else; RMSE = evriio(mfilename,varargin{1},options); end
    return;
end

if nargin < 5 | isempty(options);
    options = clusterfunc('options');
else
    options = reconopts(options,'clusterfunc');
end

options.MethodOptions.preprocessing=options.Preprocess;
options.CrossvalOpt.preprocessing=options.Preprocess;
options.CrossvalOpt.rmoptions = options.MethodOptions;
o = options;


Class = X.class{1,o.WhichClass};
UClass = num2cell(unique(Class));
AllClasses{1}=UClass;
PreproUsed = {};

if nargin<3 | isempty(Xtst)
    testset=false;
else
    testset=true;
end

if testset
    [rmse,lvs,rmsep,indi,predictions,precnumXX,ModelHere] = modelthese(X,Y,o,UClass,Xtst,Ytst);
    RMSE=[rmse rmsep];
    Ypred.crossval(:,length(UClass))=predictions.crossval;
    Ypred.testset(:,length(UClass))=predictions.testset;
else
    [rmse,lvs,~,indi,predictions,precnumXX,ModelHere] = modelthese(X,Y,o,UClass);
    RMSE=rmse;
    Ypred.crossval(:,length(UClass))=predictions.crossval;
end
Models{length(UClass)}=ModelHere;
PreproUsed{1}=precnumXX;

UClassNow=UClass;
merged{1} = UClassNow;
linkin = [];
other.RMSECV=indi.rmsecv;
counter=1;
% First calculate individual errors for plotting

while length(UClassNow)>1
    counter=counter+1;
    if length(UClassNow)>1
        disp(' ')
        disp(['Merging from ',num2str(length(UClassNow)),' clusters'])
    end
    % Test which two class should be merged
    ResHere=[];
    
    for i=1:(length(UClassNow)-1)
        for j = i+1:length(UClassNow)
            % disp(['Testing combining sub class ',num2str(i),' & ',num2str(j)])
            UChere = mergecluster(UClassNow,i,j);
            if testset
                [rmsecv,lvs,rmsep,individual{i,j},pred{i,j},precnum{i,j},ModelHere{i,j}] = modelthese(X,Y,o,UChere,Xtst,Ytst);
                ResHere=[ResHere;[i j rmsecv rmsep]];
            else
                [rmsecv,lvs,~,individual{i,j},pred{i,j},precnum{i,j},ModelHere{i,j}] = modelthese(X,Y,o,UChere);
                ResHere=[ResHere;[i j rmsecv]];
            end
            fprintf('.')
            %Combine pairwise
        end
    end
    % Merge them
    [a,b]= min(ResHere(:,3));
    i=ResHere(b,1);
    j=ResHere(b,2);
    UClassNow= mergecluster(UClassNow,i,j);
    AllClasses{counter}=UClassNow;    
    Ypred.crossval(:,length(UClassNow))=pred{i,j}.crossval;
    if testset
        Ypred.testset(:,length(UClassNow))=pred{i,j}.testset;
    end

    
    RMSE=[RMSE;ResHere(b,3:end)];
    merged{counter} = UClassNow;
    
    PreproUsed{counter}=precnum{i,j};
    Models{length(UClassNow)}=ModelHere{i,j};

    indivi_err = individual{i,j}.rmsecv;
    other.RMSECV(counter,1:length(indivi_err))=indivi_err;
end
other.Classes = AllClasses;

%% Plotting
figure
% OVERALL RESULT
h=bar([size(RMSE,1):-1:1],RMSE(:,:));
g=axis;
g(3) = min(RMSE(:))*.9;
axis(g);
% for i=2:length(merged)
%     text(length(merged{i}),0,num2str(merged{i}{end}),'rotation',90,'fontweight','bold')
% end
for i=2:length(merged)
    cc = other.Classes{i};
    for j=1:length(cc)
        thisher = num2str(cc{j});
        text(length(merged{i}),max(RMSE(i,:))*(1+j/30),thisher,'fontsize',9)
    end
end
xlabel('How many models')
ylabel('RMSE')
legend({'RMSECV';'RMSEP'})

% BREAK DOWN TO EACH CLASS
figure
h=bar([size(RMSE,1):-1:1],other.RMSECV);
for i=2:length(merged)
    cc = other.Classes{i};
    for j=1:length(cc)
        thisher = num2str(cc{j});
        text(length(merged{i}),max(RMSE(i,:))*(1+j/30),thisher,'fontsize',9)
    end
end
xlabel('How many models')
ylabel('RMSECV for individual clusters')


% Plot bias if test set present
if testset
    figure
    clear bias
    UClassTST=Xtst.class{1,o.WhichClass};
    for j=1:size(Ypred.testset,2)
        biasall=Ypred.testset(:,j)-Ytst.data;
        for i=1:length(UClass)
            id=find(UClassTST==UClass{i});
            bb(i,1)= sum(biasall(id))/length(id);
        end
        bias(:,j)=bb;
    end
    bar(bias')
    xlabel('How many models')
    ylabel('Bias for individual classes')
    disp(' ')
    
       % make labels
    LOOKup = X.classlookup{1,o.WhichClass};
    numb=[];
    for j=1:size(LOOKup,1);
        numb=[numb LOOKup{j,1}];
    end
    Nam={};
    co=0;
    for j=1:length(UClass)
        co=co+1;
       j2=find(numb==UClass{j}) 
       Nam{co}=LOOKup{j2,2};
    end
    legend(Nam)
else
    bias=nan;
end

function [rmsecv,lvs,rmsep,individual,predictions,precnum,models,bias] = modelthese(X,Y,o,UClass,Xtst,Ytst)
% o is options from above
% UClass is the current classes in a cell. E.g. if class 1 and 6 are merged
% then UClass{1}={1 6}

rmsep=NaN; % Just for if there is no test set

DoDA = false;
if isempty(Y) % Then we assume a class variable and PLSDA
    DoDA = true;
    DAClass = o.modeloptions.DAClass;
end

Class = X.class{1,o.WhichClass};
lvs = [];
calsamps=[];
tstsamps=[];
if nargin>4
    PredTst=repmat(NaN,size(Ytst));
end
CVTst=repmat(NaN,size(Y));
models={};
for i=1:length(UClass)
    id = false(size(X,1),1);
    if nargin>4
        idtst = false(size(Xtst,1),1);
    end
    for j=1:length(UClass{i})
        if length(UClass{i})==1
            U = UClass{i};
        else
            U = UClass{i}(j);
        end
        id(X.class{1,o.WhichClass}==U)=true;
        if nargin>4
            idtst(Xtst.class{1,o.WhichClass}==U)=true;
        end
    end
    if iscell(o.Preprocess{1}) % Then each cell contains different preprocessing settings and we run over all of them
        A=[];
        for pnum = 1:length(o.Preprocess{1})
            o2=o;
            sx = o.Preprocess{1}{pnum};
            sy = o.Preprocess{2};
            o2.CrossvalOpt.preprocessing=cell(1,2);
            o2.CrossvalOpt.preprocessing{1}=sx;
            o2.CrossvalOpt.preprocessing{2}=sy;
            if DoDA
                modl{pnum} = crossval(X(id,:),X(id,:).class{1,DAClass},o.RegressionMethod,o.CrossvalMethod,o.MaxLV,o2.CrossvalOpt);
            else
                modl{pnum} = crossval(X(id,:),Y(id,o.WhichY),o.RegressionMethod,o.CrossvalMethod,o.MaxLV,o2.CrossvalOpt);
            end
            fprintf('-')
            [a,b]=min(modl{pnum}.rmsecv);
            A=[A a];
        end
        [a,precnum{i}]=min(A);
        model = modl{precnum{i}};
        [a,b]=min(model.rmsecv);        
    else
        if DoDA
            model = crossval(X(id,:),X(id,:).class{1,DAClass},o.RegressionMethod,o.CrossvalMethod,o.MaxLV,o.CrossvalOpt);
        else
            model = crossval(X(id,:),Y(id,o.WhichY),o.RegressionMethod,o.CrossvalMethod,o.MaxLV,o.CrossvalOpt);
        end
        [a,b]=min(model.rmsecv);
        precnum=NaN;
    end
    lvs(i) = b;
    rmsecv(i) = model.rmsecv(b);
    calsamps(i)=size(X(id,:),1);
    CVTst(find(id))=squeeze(model.cvpred(:,:,b));
    
    opt = o.MethodOptions;
    if iscell(o.Preprocess{1}) % Then each cell contains different preprocessing settings and we run over all of them
        sx = o.Preprocess{1}{precnum{i}};
        sy = o.Preprocess{2};
        opt.preprocessing=cell(1,2);
        opt.preprocessing{1}=sx;
        opt.preprocessing{2}=sy;
    else
        opt.preprocessing{1}=o.Preprocess{1};
        opt.preprocessing{2}=o.Preprocess{2};
    end
    opt.display = 'off';
    opt.plots = 'off';
    Xc = X(id,:);
    Yc = Y(id,o.WhichY);
    if nargin>4 % testsets
        model = pls(Xc,Yc,b,opt);
        xt = Xtst(idtst,:);
        yt = Ytst(idtst,o.WhichY);
        pred = pls(xt,yt,model,opt);
        rmsep(i)=pred.detail.rmsep(end);
        tstsamps(i)=size(Xtst(idtst,:),1);
        PredTst(find(idtst)) = pred.pred{2};
    else
        model = pls(Xc,Yc,b,opt);
    end
    if nargin>4
        models{i}={model Xc Yc xt yt};
    else
        models{i}={model Xc,Yc};
    end
end
individual.rmsecv = rmsecv;
predictions.crossval = CVTst;
if nargin>4
    predictions.testset = PredTst;
end
rmsecv = sqrt(sum((rmsecv.^2).*calsamps)/sum(calsamps));
if nargin>4
     rmsep = sqrt(sum((rmsep.^2).*tstsamps)/sum(tstsamps));
     individual.rmsep = rmsep;
end
lvs;

function NewClust = mergecluster(UClass,i,j);
Extr=[];
if length(UClass{i})==1
    Extr=[Extr UClass{i}];
else
    for k=1:length(UClass{i})
        Extr=[Extr UClass{i}(k)];
    end
end
if length(UClass{j})==1
    Extr=[Extr UClass{j}];
else
    for k=1:length(UClass{j})
        Extr=[Extr UClass{j}(k)];
    end
end
NewClust= UClass([1:i-1 i+1:j-1 j+1:end]);
NewClust{end+1}=Extr;
