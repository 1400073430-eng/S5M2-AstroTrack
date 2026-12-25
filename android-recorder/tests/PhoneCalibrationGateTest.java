package org.astrotrack.recorder;
public final class PhoneCalibrationGateTest {
    private static final double G=9.80665;
    private static final double[] Q={1,0,0,0}, ZERO={0,0,0}, FIELD={40,0,0};
    private static long now;
    private static void require(boolean b,String message){if(!b)throw new AssertionError(message);}
    private static PhoneCalibrationGate fresh(){now=1_000_000_000L;return new PhoneCalibrationGate();}
    private static void event(PhoneCalibrationGate g,double[] a,double[] w,double[] m,double[] q,int ma,int ra,boolean fresh){
        now+=50_000_000L;g.feed(now,fresh,a,w,m,q,ma,ra);
    }
    private static double[] face(int f){double[] a={0,0,0};a[f/2]=(f%2==0?G:-G);return a;}
    private static void dwell(PhoneCalibrationGate g,int f,double[] field,int acc){
        for(int i=0;i<10;i++)event(g,face(f),ZERO,field,Q,acc,acc,true);
    }
    private static void six(PhoneCalibrationGate g){for(int i=0;i<6;i++)dwell(g,i,FIELD,3);}
    private static void still(PhoneCalibrationGate g,int samples,double[] gyro,boolean fresh){
        for(int i=0;i<samples;i++)event(g,face(4),gyro,FIELD,Q,3,3,fresh);
    }
    public static void main(String[] args){
        PhoneCalibrationGate g=fresh();require(g.passedAt()<0&&!PhoneCalibrationGate.ready(g.passedAt(),now),"start locked");
        six(g);require(g.mask()==63&&g.passedAt()<0,"six faces alone insufficient");
        still(g,60,ZERO,true);require(g.passedAt()<0,"three seconds not reached");still(g,2,ZERO,true);require(g.passedAt()>0&&PhoneCalibrationGate.ready(g.passedAt(),now),"complete");
        require(!PhoneCalibrationGate.ready(g.passedAt(),g.passedAt()+PhoneCalibrationGate.VALID_NS+1),"expired");
        g.reset();require(g.mask()==0&&g.passedAt()<0,"reset gate");
        g=fresh();for(int i=0;i<6;i++)dwell(g,i,FIELD,1);require(g.mask()==0&&g.passedAt()<0,"low accuracy");
        g=fresh();for(int i=0;i<6;i++)dwell(g,0,FIELD,3);require(g.mask()==1,"repeated face");
        g=fresh();for(int i=0;i<6;i++)dwell(g,i,i==5?new double[]{70,0,0}:FIELD,3);require(g.stage().equals("retry")&&g.passedAt()<0,"field inconsistency");
        g=fresh();six(g);still(g,100,new double[]{.1,0,0},true);require(g.passedAt()<0,"moving");
        g=fresh();six(g);still(g,40,ZERO,true);still(g,1,ZERO,false);still(g,40,ZERO,true);require(g.passedAt()<0,"stale interruption reset");
        g=fresh();six(g);still(g,40,ZERO,true);now+=500_000_000L;still(g,40,ZERO,true);require(g.passedAt()<0,"gap reset");
        g=fresh();six(g);still(g,40,ZERO,true);event(g,face(4),ZERO,FIELD,new double[]{Math.cos(.1),Math.sin(.1),0,0},3,3,true);still(g,40,ZERO,true);require(g.passedAt()<0,"attitude drift");
        g=fresh();for(int j=0;j<100;j++)event(g,face(4),ZERO,FIELD,new double[]{Double.NaN,0,0,0},3,3,true);require(g.mask()==0,"nonfinite");
        System.out.println("PhoneCalibrationGate: 12 assertion groups passed (synthetic, non-camera).");
    }
}
