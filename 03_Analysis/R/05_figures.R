# Run after generating the CSV tables. Also works as source("R/05_figures.R")
# from the project directory. All marks come from analysis outputs.
suppressPackageStartupMessages(library(ggplot2))
local({
  read_table <- function(name) read.csv(file.path("results",paste0(name,".csv")))
  ink <- "#193448"
  petrol <- "#006C70"
  deep <- "#21548B"
  rust <- "#B34524"
  gray <- "#5A6B74"
  fog <- "#DDE5E8"
  paper <- "#F3F7F8"
  panel <- theme_minimal(base_size=11.5,base_family="sans") +
    theme(axis.title=element_text(size=10.8,colour=ink),
          axis.title.x=element_text(margin=margin(t=6)),
          axis.title.y=element_text(margin=margin(r=6)),
          axis.text=element_text(colour=ink,size=9.7),
          axis.text.x=element_text(margin=margin(t=4)),
          axis.text.y=element_text(margin=margin(r=4)),
          legend.position="bottom",legend.text=element_text(size=10,colour=ink),
          legend.title=element_blank(),legend.key.width=grid::unit(18,"pt"),
          legend.spacing=grid::unit(1,"pt"),legend.margin=margin(t=0,b=0),
          legend.box.spacing=grid::unit(3,"pt"),
          plot.title=element_text(face="bold",colour=ink,size=11.4,margin=margin(b=7)),
          plot.title.position="plot", plot.margin=margin(5,7,4,4),
          panel.grid.minor=element_blank(),panel.grid.major.x=element_blank(),
          panel.grid.major.y=element_line(linewidth=.3,colour=fog),
          strip.text=element_text(size=10.6,face="bold",colour=ink),
          strip.background=element_rect(fill=paper,colour=NA),
          panel.spacing=grid::unit(11,"pt"))
  save <- function(name, p, h=3.25,w=7.3) {
    path <- file.path("figures",paste0(name,".png"))
    ggsave(path,plot=p,device=ragg::agg_png,width=w,height=h,units="in",dpi=320,bg="white")
  }
  twin <- function(p,q,relw=c(1,1)) gridExtra::arrangeGrob(p,q,nrow=1,widths=relw)
  pct <- function(x) sprintf("%.0f%%",100*x)
  gridx <- function() scale_x_continuous(breaks=seq(.1,.9,.2),expand=expansion(mult=.02))
  raw <- read_table("example_readings")
  av <- read_table("example_means")
  tests <- read_table("example_tests")
  tests$y <- c(1.75,.65)
  tests$label <- c(paste(nrow(raw),"readings"),paste(nrow(av),"unit means"))
  # Keep the same symbol and horizontal position for each independent unit.
  a <- ggplot(raw,aes(unit,value)) +
    stat_summary(fun.min=min,fun.max=max,geom="linerange",colour="#ADBDC6",linewidth=.31)+
    geom_point(shape=1,size=1.35,colour="#697E8A",stroke=.32)+
    geom_point(data=av,aes(unit,mean,colour=factor(group)),size=1.95,shape=16)+
    geom_vline(xintercept=20.5,colour=gray,linetype=3)+
    annotate("text",x=c(10.5,30.5),y=7.3,label=c("Group 0","Group 1"),
             size=3.35,colour=c(deep,petrol),fontface="bold")+
    scale_colour_manual(values=c(deep,petrol),guide="none")+
    scale_x_continuous(breaks=c(1,10,20,30,40))+
    labs(x="Independent unit",y="Reading (arbitrary units)",title="A   Five readings per unit")+panel
  b <- ggplot(tests,aes(y=y,x=contrast,colour=method))+
    geom_vline(xintercept=0,linetype=2,linewidth=.5,colour=gray)+
    geom_segment(aes(x=lo,xend=hi,yend=y),linewidth=1.05)+
    geom_point(size=3.2)+
    geom_text(aes(y=y+.3,label=label),fontface="bold",size=3.35)+
    geom_text(aes(y=y-.29,label=sprintf("p = %.3f",p)),size=3.35)+
    scale_colour_manual(values=c(rust,petrol),guide="none")+
    scale_x_continuous(limits=c(-.45,2.05),breaks=seq(0,2,.5))+
    scale_y_continuous(limits=c(.04,2.4),breaks=NULL)+
    labs(x="Mean difference (95% CI)",y=NULL,title="B   Same difference, two tests")+
    panel+theme(panel.grid.major.x=element_line(colour=fog,linewidth=.3))
  save("Fig1_units",twin(a,b,c(1.25,1)),h=2.95)

  full <- read_table("all_integer_designs")
  tbl <- subset(full,budget==600 & m<=40)
  curves <- read_table("oracle_curves")
  case <- subset(curves,budget==600)
  sim <- read_table("normal_experiments")
  pts <- subset(sim,method=="unit" & rho==.2)
  peak <- tbl[which.max(tbl$at_020),]
  a <- ggplot(tbl,aes(m,at_020))+
    geom_line(colour=deep,linewidth=.72)+
    geom_point(data=pts,aes(m,rejection_at_delta1),colour=deep,fill="white",size=2,shape=21,stroke=.6)+
    geom_point(data=peak,colour=rust,size=2.7)+
    annotate("text",x=peak$m+1,y=peak$at_020+.041,label=sprintf("Peak at %d readings",peak$m),
             hjust=0,colour=rust,fontface="bold",size=3.3)+
    scale_x_continuous(breaks=c(1,5,10,20,30,40))+
    scale_y_continuous(breaks=seq(.30,.70,.1),limits=c(.26,.71),labels=pct)+
    labs(x="Readings per unit",y="Power",title="A   Exact power at ICC 0.20")+panel
  b <- ggplot(case,aes(rho))+
    geom_line(aes(y=continuous_m),colour=gray,linetype=2,linewidth=.65)+
    geom_step(aes(y=oracle_m),colour=petrol,linewidth=.9)+
    annotate("text",x=.345,y=8.8,label="Continuous guide",colour=gray,hjust=0,size=3.25)+
    annotate("segment",x=.21,xend=.32,y=6.15,yend=8.6,colour=gray,linewidth=.35)+
    annotate("text",x=.49,y=5.7,label="Integer optimum",colour=petrol,hjust=0,size=3.2,fontface="bold")+
    annotate("segment",x=.42,xend=.48,y=3.15,yend=5.45,colour=petrol,linewidth=.35)+
    scale_y_continuous(breaks=c(1,3,5,7,10),limits=c(.5,10.5))+gridx()+
    labs(x="True ICC",y="Readings per unit",title="B   If the ICC were known")+panel
  save("Fig2_power",twin(a,b),h=3.0)

  # Axes differ in the two panels to expose inflated type I error and the 5% region.
  tnaive <- subset(sim,method=="naive" & rho==.2)
  alpha_label <- function(count) sprintf("%.2f%%",100*tnaive$theoretical_size[tnaive$m==count])
  names_tests <- c(unit="Unit means",reml="REML")
  near5 <- subset(sim,rho==.2 & method!="naive" & m %in% c(1,2,5,10,20,40))
  near5$analysis <- factor(near5$method,levels=c("unit","reml"),labels=unname(names_tests))
  near5$xm <- match(near5$m,c(1,2,5,10,20,40)) + ifelse(near5$method=="unit",-.12,.12)
  a <- ggplot(tnaive,aes(m,size))+
    geom_hline(yintercept=.05,colour=gray,linetype=2)+
    geom_line(aes(y=theoretical_size),colour=rust,linewidth=.75)+
    geom_point(size=2,shape=21,stroke=.65,colour=rust,fill="white")+
    annotate("segment",x=5,xend=4,y=.163,yend=.266,colour=rust,linewidth=.34)+
    annotate("text",x=4.25,y=.29,label=alpha_label(5),fontface="bold",colour=rust,size=3.25)+
    annotate("text",x=39,y=.572,label=alpha_label(40),fontface="bold",hjust=1,colour=rust,size=3.4)+
    annotate("text",x=40,y=.095,label="5% target",colour=gray,hjust=1,size=3.3)+
    scale_y_continuous(labels=pct,breaks=seq(0,.6,.1),limits=c(0,.61))+
    scale_x_continuous(breaks=c(1,5,10,20,30,40))+
    labs(title="A   Treating readings as independent",x="Readings per unit",y="False-positive rate")+panel
  b <- ggplot(near5,aes(xm,size,colour=analysis,shape=analysis))+
    geom_hline(yintercept=.05,colour=gray,linetype=2)+
    geom_linerange(aes(ymin=size-1.96*size_mcse,ymax=size+1.96*size_mcse),linewidth=.65)+
    geom_point(size=2.1)+scale_color_manual(values=c(deep,petrol))+
    scale_shape_manual(values=c(16,17))+
    scale_x_continuous(breaks=1:6,labels=c(1,2,5,10,20,40),expand=expansion(mult=.07))+
    scale_y_continuous(labels=function(x) sprintf("%.1f%%",x*100),breaks=seq(.046,.054,.002),
                       limits=c(.045,.055))+
    labs(title="B   Accounting for the unit",x="Readings per unit",y="False-positive rate")+panel
  save("Fig3_errors",twin(a,b),h=3.1)

  # Compare the same two fixed designs at both budgets.
  risk <- do.call(rbind,lapply(c(600,1200),function(B) {
    z <- subset(curves,budget==B)
    do.call(rbind,lapply(c(3,5), function(count) {
      n <- floor(B/(2*(10+count)))
      p <- power.t.test(n=n,sd=sqrt(5*(z$rho+(1-z$rho)/count)),delta=1,strict=TRUE)$power
      data.frame(icc=z$rho, loss=100*(z$best_power-p),
                 readings=paste(count,"readings"),budget=B)
    }))
  }))
  risk$label <- factor(risk$budget,levels=c(600,1200),labels=c("KRW 6 million","KRW 12 million"))
  z <- do.call(rbind,lapply(split(risk,list(risk$budget,risk$readings)),function(d) d[which.max(d$loss),]))
  z$xpos <- ifelse(z$icc==.1,.14,.86)
  a <- ggplot(risk,aes(icc,loss,colour=readings,linetype=readings))+
    geom_line(linewidth=.85)+
    geom_point(data=z,size=2.4)+
    geom_text(data=z,aes(label=sprintf("%.2f",loss),x=xpos,y=loss+.95,hjust=as.numeric(icc>.50)),
              fontface="bold",show.legend=FALSE,size=3.4)+
    facet_wrap(~label,nrow=1)+
    scale_linetype_manual(values=c("solid","longdash"))+
    scale_colour_manual(values=c(deep,petrol))+
    scale_x_continuous(breaks=seq(.1,.9,.2),expand=expansion(mult=.04))+
    scale_y_continuous(limits=c(-.01,14.35),breaks=seq(0,12,3))+
    labs(x="True ICC",y="Power lost (percentage points)")+panel
  save("Fig4_regret",a,h=3.05)

  err <- read_table("icc_misspecification")
  price_of_error <- function(a,r) sprintf("%.2f",100*err$loss[err$assumed==a & err$actual==r])
  ticks <- seq(.1,.9,.1)
  a <- ggplot(err,aes(assumed,actual,fill=100*loss))+
    geom_raster()+geom_abline(slope=1,intercept=0,linewidth=.35,linetype=2,colour="#152A3A")+
    geom_point(data=subset(err,(assumed==.8 & actual==.2)|(assumed==.2 & actual==.8)),
               shape=21,size=3.2,stroke=.85,colour="black",fill=NA)+
    annotate("text",x=.223,y=.80,label=price_of_error(.2,.8),hjust=0,fontface="bold",colour=ink,size=3.4)+
    annotate("text",x=.775,y=.20,label=price_of_error(.8,.2),hjust=1,fontface="bold",colour="white",size=3.4)+
    scale_fill_gradientn(colours=c("#F5F8F7","#C0E1DC","#6DB7B4","#287984","#184565","#081F35"),
                         values=c(0,2,5,10,20,41)/41,limits=c(0,41),breaks=c(0,5,10,20,30,40))+
    scale_x_continuous(breaks=ticks,expand=c(0,0))+
    scale_y_continuous(breaks=ticks,expand=c(0,0))+
    guides(fill=guide_colorbar(title="Power loss\n(points)",barheight=grid::unit(1.9,"in"),
                              barwidth=grid::unit(.2,"in")))+
    labs(x="ICC assumed during planning",y="True ICC")+panel+
    theme(legend.position="right",legend.title=element_text(size=10,colour=ink),
          panel.grid=element_blank(),axis.text=element_text(size=9.4))
  save("Fig5_misspecification",a,h=3.9,w=6.8)

  pilot <- read_table("historical_pilots")
  z <- subset(pilot,budget==600)
  ll <- rbind(data.frame(icc=z$rho,pp=z$expected_loss*100,rule=paste(z$J,"pilot units")),
              data.frame(icc=case$rho,pp=100*(case$best_power-case$minimax_power),rule="Fixed at five"))
  ll$rule <- factor(ll$rule,levels=c("Fixed at five","10 pilot units","30 pilot units","100 pilot units"))
  a <- ggplot(ll,aes(icc,pp,colour=rule,linetype=rule))+
    geom_line(linewidth=.85)+
    scale_colour_manual(values=c(ink,rust,deep,petrol))+
    scale_linetype_manual(values=c("longdash","solid","dotdash","dotted"))+
    scale_y_continuous(breaks=0:6,expand=expansion(mult=c(.02,.06)))+
    gridx()+labs(x="True ICC",y="Expected power loss (points)")+panel
  save("Fig6_pilot",a,h=3.15)

  s <- read_table("cost_effect_sensitivity")
  s$prices <- sprintf("%d / %s",s$unit_cost,format(s$reading_cost,trim=TRUE))
  s$prices <- factor(s$prices,levels=rev(unique(s$prices[order(s$unit_cost,s$reading_cost)])))
  s$contrast <- factor(s$delta,levels=c(.2,.5,.8,1),labels=c("Effect 0.2","Effect 0.5","Effect 0.8","Effect 1.0"))
  a <- ggplot(s,aes(factor(budget/100),prices,fill=minimax_m))+
    geom_tile(colour="white",linewidth=.35)+
    geom_text(aes(label=minimax_m,colour=minimax_m>=7),size=3.1,fontface="bold")+
    scale_colour_manual(values=c("FALSE"=ink,"TRUE"="white"),guide="none")+
    scale_fill_gradientn(colours=c("#EEF5F7","#AAD5D0","#39858B","#185268","#0F304A"),guide="none")+
    facet_wrap(~contrast,nrow=1)+
    scale_x_discrete(expand=c(0,0))+scale_y_discrete(expand=c(0,0))+
    labs(x="Budget (million KRW)",y="Unit / reading cost")+panel+
    theme(panel.grid=element_blank(),panel.spacing=grid::unit(6.5,"pt"))
  save("Fig7_sensitivity",a,h=3.35)
  target <- read_table("budget_for_80pct")
  best <- target[which.min(target$cost),]
  a <- ggplot(target,aes(m,cost/100))+
    geom_hline(yintercept=6,colour=gray,linetype=2)+
    geom_line(colour=petrol,linewidth=.75)+geom_point(size=1.65,colour=petrol)+
    geom_point(data=best,colour=rust,size=3)+
    annotate("segment",x=7.3,xend=10,y=9.1,yend=14.6,colour=rust,linewidth=.4)+
    annotate("text",x=10.2,y=15.4,label=sprintf("%d readings, KRW %.2f million",best$m,best$cost/100),hjust=0,
             colour=rust,size=3.55,fontface="bold")+
    annotate("text",x=41,y=6.8,label="Original budget",colour=gray,hjust=1,size=3.4)+
    scale_y_continuous(breaks=seq(6,21,3),limits=c(5.4,20.2))+
    scale_x_continuous(breaks=c(1,5,7,10,15,20,25,30,35,40))+
    labs(x="Readings per unit",y="Required budget (million KRW)")+panel
  save("Fig8_target",a,h=2.95)
})
