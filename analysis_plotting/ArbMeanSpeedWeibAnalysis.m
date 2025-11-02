
%%% Set desired mean/std speed, define Weibull parameters
sz=50;
nMu1 = 3;
mu1s=[2,3,4];
mu2=linspace(1,50,sz);
%mu2 = 10;

xx=100;
yy=linspace(-50,50,400);
% zz=247;

% Stack height
h0=20;

a=zeros(sz,nMu1);
b=zeros(sz,nMu1);
concs=zeros(sz,nMu1);
conc_errs=zeros(sz,nMu1);
for p=1:nMu1
    mu1=mu1s(p);
    %%% Fit Weibull to speed data
    for q=1:sz
        fobj=@(ab) (weib1(ab(1),ab(2))-mu1)^2+(weib2_pcnt(ab(1),ab(2))-mu2(q))^2;
        A=[];
        B=[];
        Aeq=[];
        Beq=[];
        lb=[0,0];
        ub=[];
        [val,F,exitflag,output,JAC] = fmincon(fobj,[2.1,1.36],A,B,Aeq,Beq,lb,ub);
        a(q,p)=val(1);
        b(q,p)=val(2); 
    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%    
    pds=cell(sz,1);
    for n=1:length(pds)
        ppdd=makedist('Weibull','A',a(n,p),'B',b(n,p));
        pds{n}=ppdd;
    end

    conc=zeros(sz,1);
    conc_err=zeros(sz,1);
    for k=1:length(pds)
        %%% Pull random list of velocities
        pd=pds{k};
        test_vel=random(pd,[1000,1]);
        test_time= datetime('02/14/2022 20:36:41');
        classes=zeros(length(test_vel),1);
        
        for r=1:length(test_vel)
            vel=test_vel(r);
            [cls,~]=stability_class_conc(vel,test_time);
            classes(r)=cls;
        end
        
        [zcls,~]=stability_class_conc(mu1,test_time);
        [hhh,~]=plumerise(xx,mu1,zcls);
        zz=hhh+h0;
        test_conc=zeros(length(test_vel),1);
        
        for m=1:length(test_vel)
            vel=test_vel(m);
            stability=classes(m);
            [CCC,sigma_y,sigma_z,height,x_f]=GaussianConcCube(xx,yy,zz,h0,vel,stability);
            CCC=mean(CCC);
            test_conc(m)=CCC;
        end
        conc(k)=mean(test_conc);
        conc_err(k)=std(test_conc);
    end
    concs(:,p)=conc;
    conc_errs(:,p)=conc_err;
end
    


%%% Plotting
figure
subplot(1,2,1)
plot(mu2,concs(:,1))
xlabel('std speed (% of mean speed)')
ylabel('concentration (ppm)')
hold on
for h=1:length(mu1s)-1
    plot(mu2,concs(:,h+1))
end
hold off
leg = legend('2','3','4');
title(leg,'avg speed (m/s)')
xlabel('std speed (% of mean speed)')
ylabel('concentration (ppm)')

subplot(1,2,2)
plot(mu2,conc_errs(:,1))
xlabel('std speed (% of mean speed)')
ylabel('std concentration (ppm)')
hold on
for h=1:length(mu1s)-1
    plot(mu2,conc_errs(:,h+1))
end
hold off
leg = legend('2','4');
title(leg,'avg speed (m/s)')
xlabel('std speed (% of mean speed)')
ylabel('std concentration (ppm)')


