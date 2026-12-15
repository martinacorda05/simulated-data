
clc
clear all
close all 

%% Add path 
%%
% To run this code, the SEED-G toolbox is required 

% Anzolin A, Toppi J, Petti M, Cincotti F and Astolfi L 2021 
% Seed-g: Simulated eeg data generator for testing connectivity 
% algorithms Sensors 21

addpath(genpath('C:\Users\marti\OneDrive - Politecnico di Milano\Progetto Dottorato\SEED-G-toolbox-main'));
 
%% Load of real sources from the toolbox for AR components 

path='C:\Users\marti\OneDrive - Politecnico di Milano\Progetto Dottorato\SEED-G-toolbox-main\real data\';
name='sLOR_cortical_sources.mat'; 
load([path name]);
data=EEG.samp; 
fs=EEG.fSamp; 

%% Parameters 

Nodes=3; % number of nodes 
p=5; % Order of the model 
DataLength=fs; % Length of the simulated data 
Trials =100; % Number of trials 
SNR =10; % Signal to noise ratio 

%% plot  spettro di data 

[Pxx, f] = pwelch(squeeze(data(:,:,1)), [], [], [], fs);

plot(f, Pxx)
grid on
xlabel('Frequenza [Hz]')
ylabel('PSD [dB/Hz]')
title('Densità spettrale di potenza')


%% Model definition 
% connection positions and values 
Model=zeros(Nodes,Nodes,2); 

% Delay matrix --> number of samples lag 
DelayMatrix=zeros(Nodes,Nodes); 

DelayMatrix(2,3)=0;
DelayMatrix(3,1)=3; % imposing the delay equal to 3 (arbitrarily defined)
DelayMatrix(2,1)=3;

%% Imposing a Gaussian time-varying connectivity pattern 
% Parameters are arbitrarily defined

Cmax = 0.9;        % Gaussian max value 
T_mu = 0.25;       % peak position [s]
T_sigma = 0.04;    % width [s]

t = (0:DataLength-1)/fs;

C1 = Cmax * exp(-(t-0.25).^2/(2*T_sigma^2));
C2 = Cmax * exp(-(t-0.75).^2/(2*T_sigma^2));

%%
figure
plot(t,C1,'LineWidth',2)
hold on
plot(t,C2,'LineWidth',2,'Color','r')
xlabel('time')
ylabel('Connettività')
title('Connettività variabile nel tempo')
grid on


%%
trans_null=0; % this parameter defines a step transition 

%%
%%% Time-Varying Implementation Parameters (see SEED-G TOOLBOX for more
%%% details)

% Parameters defined by the toolbox, some are not used since we are
% manually imposing a Gaussian pattern. 

CampIntPerc=[0.5 0.5]; 
CampInt=round(CampIntPerc*DataLength);
NumIntCost=length(CampInt);
Del_Range = 1:p;

%%
%%%Input for MVGC-Toolbox function 'var_to_tsdata'

mtrunc=     0;       %default
decayfac=   100;     %default
Singtr=     1;

%%% Threshold for the signal amplitude
SigLim = 80;

%sig_num =       size(Model,1);
Sw =            eye(Nodes);                  % residual covariance matrix - White Noise (input Barnett Toolbox)
AR_num =      1; %round(sig_num*AR_perc);        % number of Auto-Regressive components
ARpos=[1]; 


max_att =       Trials*100;                    
% maximum number of attempts to generate the chosen num. of trials with the same model

%%% Inputs for function "arfit_v3"
selector=      'AIK';
no_const=      'zero';

%%

%%% AR parameters evaluation from real data
for r=1:AR_num
    for tt=1:size(data,3)
        EEG_ch = data(:,r,tt); % prende un canale e un trial
        orgEEG{tt}=EEG_ch; % qui in sostanza sto prendendo il primo canale di ogni trial 
    end %cycle on real trial
    clear tt
    ar_coef(:,r) = arfit_v3(orgEEG, p, p, selector, no_const);
end

flag=1;
cont=0;

trans_samp=zeros(1, NumIntCost-1);  

%%

% number of realizations (e.g., num_rep=50, arbitrarily defined)


num_rep=50; 

Y_rep={}; 
for rep=1:num_rep
    flag=1; 
    cont=0; 
while flag==1
    cont=cont+1;
    flag=0;
    
    %%% 1.TV model generation
    %   1.1 Model generation in the constant intervals
    % for i=1:NumIntCost
    %     startInt(i)=sum(CampInt(1:i-1))+sum(trans_samp(1:i-1))+1;
    %     endInt(i)=startInt(i)-1+CampInt(i);
    %     aux=reshape(repmat(Model(:,:,i),1,CampInt(i)),[Nodes Nodes CampInt(i)]);
    %     TVmod(:,:,startInt(i):endInt(i))=aux;
    % end

    clear i
    
    % TVmod is manually modified to impose the Gaussian pattern (i.e., C1 and C2) 
    TVmod(3,1,startInt(1):startInt(2)-1)=C1(startInt(1):startInt(2)-1); 
    TVmod(2,1,startInt(2):endInt(2))=C2(startInt(2):endInt(2)); 

    % figure
    % plot(squeeze(TVmod(3,1,:))); 
    % hold on
    % plot(squeeze(TVmod(2,1,:))); 

    %% Time-varying model 
 
    for mo=1:size(TVmod,3)
        ModelDel(:,:,:,mo)=rearrangeModel(Del_Range,TVmod(:,:,mo),DelayMatrix);
        
        %%% Add Auto-Regressive coefficients on the main diagonal
        for ii=1:AR_num
            ModelDel(ARpos(ii),ARpos(ii),:,mo)=ar_coef(1:p,ii)';
        end
        
        clear ii
    end %cycle on the number of models
    
    clear mo
    
    Tr=1;
    num_iter=0;
    
    while Tr~=Trials+1
        num_iter=num_iter+1;
        
        if num_iter>max_att %Max number of attempts
            Tr=1;
            flag=1;
            num_iter=0;
            break
        end
        
        [Y,E]=var_to_tsdata_complete(ModelDel,Sw,DataLength,Singtr,mtrunc,decayfac);
        Ctr=find(abs(Y)>SigLim);
        
        if ~isempty(Ctr)
            continue
        else
            for ch=1:Nodes
                nc=randn(1,size(Y,2));
                Ynorm=norm(Y(ch,:));
                ncnorm=norm(nc);
                noise=(Ynorm/(ncnorm*sqrt(SNR)))*nc;  
                Ynoise(ch,:)=Y(ch,:)+noise;
            end
            Y_gen(:,:,Tr)=Ynoise';
            E_gen(:,:,Tr)=E';
            Tr=Tr+1;
        end
    end
    
    clear Tr Ctr num_iter
    flag_out=1;
    
    if cont>10
        flag_out=0;
        Y_gen=[];
        E_gen=[];
        break
    end
end

Y_rep{rep}=Y_gen; 

end 

%%


%% Plot of the simulated signals and noise

Nreal=size(data,1); 
t=(0:DataLength-1)/fs; 
t1=(0:Nreal-1)/fs; 
figure 
plot(Y_gen(:,:,3)); %sto plottando un trial 
title('Simulated signal');
figure
plot(t1,data(:,:,1)); 
title('Real signal'); 
figure
plot(t,E_gen(:,:,1)); 
title('Noise'); 


%% PSD

[p, fx]=pwelch(Y_gen(:,:,4),[],[],[],fs);
figure
plot(fx,p)
title('Spectrum')


%%
[p, fx] = pwelch(Y_gen(:,:,2), [], [], [], fs);

figure;
plot(fx, 10*log(p), 'LineWidth', 2); 
grid on;
legend('y1','y2','y3'); 
xlim([0 125]); 


%% save the results 

save('DelayMatrix','DelayMatrix');
save('E_gen','E_gen'); 
save('Model','Model');
save('ModelDel','ModelDel');
save('TVmod','TVmod');
save('Y_gen','Y_gen');
