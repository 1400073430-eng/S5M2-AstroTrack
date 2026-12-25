package org.astrotrack.recorder;

/** Conservative phone-only consistency check. Not absolute heading, camera or IBIS calibration. */
public final class PhoneCalibrationGate {
    public static final long FACE_NS=400_000_000L, STILL_NS=3_000_000_000L, GAP_NS=250_000_000L, VALID_NS=300_000_000_000L;
    private static final double G=9.80665;
    private int mask=0,pending=-1;
    private long dwellStart=-1,last=-1,stillStart=-1,passedAt=-1;
    private double minField=Double.POSITIVE_INFINITY,maxField=0;
    private double[] stillQ;
    private String stage="orientation";
    public int mask(){return mask;}
    public long passedAt(){return passedAt;}
    public String stage(){return stage;}
    public long stillElapsed(long now){return stillStart<0?0:Math.max(0,now-stillStart);}
    public static boolean ready(long stamp,long now){return stamp>0&&now>=stamp&&now-stamp<=VALID_NS;}
    public void reset(){mask=0;pending=-1;dwellStart=last=stillStart=passedAt=-1;minField=Double.POSITIVE_INFINITY;maxField=0;stillQ=null;stage="orientation";}
    private void clearDwell(){pending=-1;dwellStart=-1;stillStart=-1;stillQ=null;}
    private static double norm(double[] v){double s=0;for(double x:v){if(!Double.isFinite(x))return Double.NaN;s+=x*x;}return Math.sqrt(s);}
    private static double angle(double[] a,double[] b){double d=0;for(int i=0;i<4;i++)d+=a[i]*b[i];return 2*Math.acos(Math.min(1,Math.abs(d)/(norm(a)*norm(b))));}
    /** Feed fresh, aligned readings; do not infer unavailable values. */
    public void feed(long time,boolean fresh,double[] gravity,double[] gyro,double[] field,double[] q,int fieldAccuracy,int rotationAccuracy){
        if(passedAt>0||stage.equals("retry"))return;
        if(time<=0||last>=time){clearDwell();stage="sensor";return;}
        if(last>0&&time-last>GAP_NS)clearDwell();last=time;
        if(!fresh||gravity==null||gyro==null||field==null||q==null||gravity.length!=3||gyro.length!=3||field.length!=3||q.length!=4){clearDwell();stage="sensor";return;}
        double g=norm(gravity),w=norm(gyro),m=norm(field),qn=norm(q);
        if(!Double.isFinite(g)||!Double.isFinite(w)||!Double.isFinite(m)||!Double.isFinite(qn)||qn<.98||qn>1.02||fieldAccuracy<2||rotationAccuracy<2||m<15||m>100){
            clearDwell();stage="quality";return;
        }
        if(mask!=63){
            stage="orientation";
            if(g<.85*G||g>1.15*G||w>.35){clearDwell();return;}
            int a=0;for(int i=1;i<3;i++)if(Math.abs(gravity[i])>Math.abs(gravity[a]))a=i;
            if(Math.abs(gravity[a])/g<.90){clearDwell();return;}
            int face=a*2+(gravity[a]<0?1:0);
            if((mask&(1<<face))!=0){clearDwell();return;}
            if(pending!=face){pending=face;dwellStart=time;return;}
            if(time-dwellStart>=FACE_NS){
                mask|=1<<face;minField=Math.min(minField,m);maxField=Math.max(maxField,m);clearDwell();
                if(mask==63){
                    if(maxField-minField>15||maxField/minField>1.25){stage="retry";return;}
                    stage="still";
                }
            }
            return;
        }
        stage="still";
        if(w>.04||g<.92*G||g>1.08*G||m<minField*.9||m>maxField*1.1){clearDwell();return;}
        if(stillStart<0){stillStart=time;stillQ=q.clone();return;}
        if(angle(stillQ,q)>Math.toRadians(1.5)){clearDwell();return;}
        if(time-stillStart>=STILL_NS){passedAt=time;stage="passed";}
    }
}
