function tests = test_default_prior
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.TestData.root = root;
testCase.TestData.oldPath = path;
addpath(root);
testCase.TestData.work = tempname;
mkdir(testCase.TestData.work);
end

function teardownOnce(testCase)
path(testCase.TestData.oldPath);
rmdir(testCase.TestData.work,'s');
end

function testSavedSamplesAndColumns(testCase)
names = {'SMI_Gaussian_noFWPrior.mat','SMI_Gaussian_wFWPrior.mat'};
for fw = 0:1
    expected = load(fullfile(testCase.TestData.root,'priors',names{fw+1}),'prior');
    for order = [0 2 4]
        [prior,name] = SMI.LoadDefaultPrior(fw,order);
        verifyEqual(testCase,name,names{fw+1});
        verifySize(testCase,prior,[100000 9]);
        verifyEqual(testCase,prior,expected.prior);
        fractions = [prior(:,1),1-prior(:,1)-prior(:,5),prior(:,5)];
        verifyGreaterThanOrEqual(testCase,fractions,0);
        verifyLessThanOrEqual(testCase,fractions,1);
        verifyEqual(testCase,sum(fractions,2),ones(100000,1),'AbsTol',1e-15);
    end
end
end

function testCompartmentWeightsRemainNonnegativeAtEveryTE(testCase)
prior = SMI.LoadDefaultPrior(true,4);
fractions = [prior(:,1),1-prior(:,1)-prior(:,5),prior(:,5)];
t2 = [prior(:,6:7),1500*ones(size(prior,1),1)];
for te = [0 60 80 100 150]
    weights = fractions.*exp(-te./t2);
    verifyGreaterThanOrEqual(testCase,weights,0);
    normalized = weights./sum(weights,2);
    verifyGreaterThanOrEqual(testCase,normalized,0);
    verifyLessThanOrEqual(testCase,normalized,1);
    verifyEqual(testCase,sum(normalized,2),ones(100000,1),'AbsTol',1e-15);
end
end

function testLoadOutsideToolboxDirectory(testCase)
oldDir = pwd;
cleanup = onCleanup(@() cd(oldDir));
cd(testCase.TestData.work);
prior = SMI.LoadDefaultPrior(false,4);
verifySize(testCase,prior,[100000 9]);
verifyEqual(testCase,prior(:,5),zeros(100000,1));
end

function testOrderSixRequiresCustomPrior(testCase)
verifyError(testCase,@() SMI.LoadDefaultPrior(false,6),'SMI:DefaultPriorOrder');
verifyError(testCase,@() SMI.LoadDefaultPrior(true,6),'SMI:DefaultPriorOrder');
end

function testDefaultFitsFixedAndVariableTE(testCase)
for variableTE = [false true]
    for fw = [false true]
        [dwi,options] = syntheticData(testCase,variableTE,fw);
        out = SMI.fit(dwi,options);
        verifyTrue(testCase,all(isfinite(out.kernel(:))));
        verifyEqual(testCase,size(out.kernel),[3 3 3 5+2*variableTE]);
        if ~fw
            verifyEqual(testCase,out.kernel(:,:,:,5),zeros(3,3,3));
        end
        log = fileread(fullfile(options.path_log,options.filename_log));
        verifyTrue(testCase,contains(log,'Training samples: 100000'));
        verifyTrue(testCase,contains(log,'saved TMI Gaussian distribution'));
        if fw
            verifyTrue(testCase,contains(log,'SMI_Gaussian_wFWPrior.mat'));
        else
            verifyTrue(testCase,contains(log,'SMI_Gaussian_noFWPrior.mat'));
        end
    end
end
end

function testDefaultMatchesExplicitGaussianPriorAtOrderFour(testCase)
[~,options] = syntheticData(testCase,false,false);
n = 30;
z = 1-2*((0:n-1)+0.5)/n;
phi = (0:n-1)*pi*(3-sqrt(5));
dirs = [sqrt(1-z.^2).*cos(phi); sqrt(1-z.^2).*sin(phi); z];
options.b = [0 ones(1,n) 2*ones(1,n)];
options.dirs = [[0;0;1] dirs dirs];
options.beta = ones(size(options.b));
options.Lmax = [0 4 4];
options.RotInv_Lmax = 4;
options = rmfield(options,'Degree_Kernel_PR'); % Exercise default cubic regression.
signal = exp(-options.b.*(0.4+1.1*options.dirs(3,:).^2));
dwi = repmat(reshape(signal,1,1,1,[]),3,3,3,1);
prior = SMI.LoadDefaultPrior(false,4);
for suppliedTE = [false true]
    if suppliedTE
        options.TE = 80*ones(size(options.b));
    end
    automatic = SMI.fit(dwi,options);
    custom = options;
    custom.MLTraining.bounds = NaN;
    if suppliedTE
        custom.MLTraining.prior = prior; % Retain stored T2 values.
    else
        custom.MLTraining.prior = prior(:,[1:5 8:9]); % Legacy compact layout.
    end
    explicit = SMI.fit(dwi,custom);
    verifyTrue(testCase,all(isfinite(automatic.kernel(:))));
    verifyEqual(testCase,size(automatic.kernel),[3 3 3 7]);
    verifyEqual(testCase,automatic.kernel,explicit.kernel,'AbsTol',1e-10);
end
end

function testCustomUniformPriorStillWorks(testCase)
[dwi,options] = syntheticData(testCase,false,false);
options.MLTraining.bounds = [0.05 1 1 0.1 0 50 50 0.05; ...
                            0.95 3 3 1.2 0.2 150 120 0.99];
options.MLTraining.Ntraining = 500;
out = SMI.fit(dwi,options);
verifyTrue(testCase,all(isfinite(out.kernel(:))));
log = fileread(fullfile(options.path_log,options.filename_log));
verifyTrue(testCase,contains(log,'Training samples: 500'));
verifyTrue(testCase,contains(log,'Lower bounds for training (uniform distribution)'));
verifyFalse(testCase,contains(log,'saved TMI Gaussian distribution'));
end

function testCustomPriorCountsAndLegacyLayout(testCase)
% Includes variable-TE/FW, where the second fit needs the actual row count.
for variableTE = [false true]
    [dwi,options] = syntheticData(testCase,variableTE,true);
    prior = SMI.LoadDefaultPrior(true,4);
    prior = prior(1:500,:);
    if ~variableTE
        prior = prior(:,[1:5 8:9]);
    end
    options.MLTraining.bounds = NaN;
    options.MLTraining.prior = prior;
    out = SMI.fit(dwi,options);
    verifyTrue(testCase,all(isfinite(out.kernel(:))));
    log = fileread(fullfile(options.path_log,options.filename_log));
    verifyTrue(testCase,contains(log,'Training samples: 500'));
    verifyTrue(testCase,contains(log,'Training data provided by the user'));
end
end

function [dwi,options] = syntheticData(testCase,variableTE,fw)
% Small isotropic acquisition exercises training and both FW passes cheaply.
options.b = [0 1 2];
options.TE = [];
if variableTE
    options.b = [0 1 2 0 1 2];
    options.TE = [60 60 60 100 100 100];
end
n = numel(options.b);
options.dirs = repmat([1;0;0],1,n);
options.beta = zeros(1,n);
options.Lmax = zeros(1,n);
options.RotInv_Lmax = 0;
options.Degree_Kernel_PR = 1;
options.Nlevels = 1;
options.sigma = 0.02*ones(3,3,3);
options.mask = true(3,3,3);
options.path_log = testCase.TestData.work;
options.filename_log = sprintf('fit_%d_%d.txt',variableTE,fw);
if fw
    options.compartments = {'FW','EAS','IAS'};
end
signal = exp(-options.b);
if variableTE
    signal = signal.*exp(-options.TE/80);
end
dwi = repmat(reshape(signal,1,1,1,n),3,3,3,1);
end
