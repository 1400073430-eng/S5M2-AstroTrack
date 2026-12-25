package org.astrotrack.recorder;

import android.app.Activity;
import android.content.Intent;
import android.hardware.Sensor;
import android.hardware.SensorEvent;
import android.hardware.SensorEventListener;
import android.hardware.SensorManager;
import android.os.Bundle;
import android.os.Handler;
import android.os.Looper;
import android.os.SystemClock;
import android.view.WindowManager;
import android.widget.Button;
import android.widget.LinearLayout;
import android.widget.TextView;

/** Mandatory foreground phone pre-check before local reference simulation. */
public final class CalibrationActivity extends Activity implements SensorEventListener {
    private SensorManager sm;
    private Sensor accel,gyro,mag,rot;
    private final Handler handler=new Handler(Looper.getMainLooper());
    private final PhoneCalibrationGate gate=new PhoneCalibrationGate();
    private TextView status;private Button reset,complete;
    private boolean registered=false;
    private final double[][] values=new double[4][];
    private final long[] times=new long[4];
    private int magAccuracy=0,rotAccuracy=0;
    private final Runnable tick=new Runnable(){public void run(){
        if(!registered)return;
        long n=SystemClock.elapsedRealtimeNanos();boolean fresh=true;
        for(long t:times)if(t<=0||n<t||n-t>250_000_000L)fresh=false;
        gate.feed(n,fresh,values[0],values[1],values[2],values[3],magAccuracy,rotAccuracy);
        display(n);
        if(gate.passedAt()<=0&&!gate.stage().equals("retry"))handler.postDelayed(this,50);
    }};
    @Override public void onCreate(Bundle b){
        super.onCreate(b);
        sm=(SensorManager)getSystemService(SENSOR_SERVICE);
        accel=sm.getDefaultSensor(Sensor.TYPE_ACCELEROMETER);gyro=sm.getDefaultSensor(Sensor.TYPE_GYROSCOPE);
        mag=sm.getDefaultSensor(Sensor.TYPE_MAGNETIC_FIELD);rot=sm.getDefaultSensor(Sensor.TYPE_ROTATION_VECTOR);
        LinearLayout root=new LinearLayout(this);root.setOrientation(LinearLayout.VERTICAL);root.setPadding(24,24,24,24);
        TextView intro=new TextView(this);intro.setText("星体追踪前 · 手机传感器校准\n先远离磁吸壳、扬声器和大块金属，缓慢画8字，再在手中将手机六面依次朝上、每面稳定约1秒。请握牢手机，不必抛掷，也不需要旋转相机。\n六面通过后在稳定平面静置3秒。仅通过手机一致性初筛，不代表相机姿态、IBIS或星空精度已校准。");
        root.addView(intro);
        status=new TextView(this);root.addView(status);
        reset=new Button(this);reset.setText("重新校准");root.addView(reset);
        complete=new Button(this);complete.setText("完成，进入仿真");complete.setEnabled(false);root.addView(complete);
        setContentView(root);
        reset.setOnClickListener(v->begin());complete.setOnClickListener(v->finishPassed());
        begin();
    }
    private void begin(){
        stopSensors();gate.reset();
        java.util.Arrays.fill(values,null);java.util.Arrays.fill(times,0L);magAccuracy=rotAccuracy=0;complete.setEnabled(false);
        if(accel==null||gyro==null||mag==null||rot==null){status.setText("缺少必要传感器，无法通过手机校准。时钟诊断仍可独立使用。");return;}
        boolean a=sm.registerListener(this,accel,20000,0),b=sm.registerListener(this,gyro,20000,0),c=sm.registerListener(this,mag,20000,0),d=sm.registerListener(this,rot,20000,0);
        registered=a&&b&&c&&d;
        if(!registered){sm.unregisterListener(this);status.setText("传感器读取失败，请重试。");return;}
        getWindow().addFlags(WindowManager.LayoutParams.FLAG_KEEP_SCREEN_ON);handler.post(tick);
    }
    private void display(long now){
        String[] labels={"右侧边朝上","左侧边朝上","顶边朝上","底边朝上","屏幕朝上","屏幕朝下"};
        StringBuilder text=new StringBuilder("方向覆盖 "+Integer.bitCount(gate.mask())+"/6\n");
        for(int i=0;i<6;i++)text.append((gate.mask()&(1<<i))!=0?"✓ ":"○ ").append(labels[i]).append("\n");
        switch(gate.stage()){
        case "quality":text.append("磁场/传感器精度不足：远离磁性物体，慢慢画8字后再试。");break;
        case "sensor":text.append("传感器数据缺失或过期。");break;
        case "retry":text.append("各方向磁场强度不一致，请远离干扰源并重新校准。");break;
        case "still":text.append("六面完成，将手机放稳。静置 ").append(String.format(java.util.Locale.US,"%.1f / 3.0 s",gate.stillElapsed(now)/1.0e9));break;
        case "passed":text.append("手机一致性初筛通过！现在可以启动仿真。");break;
        default:text.append("尚未通过方向覆盖。");break;
        }
        status.setText(text.toString());complete.setEnabled(PhoneCalibrationGate.ready(gate.passedAt(),now));
    }
    private void finishPassed(){
        long now=SystemClock.elapsedRealtimeNanos();
        if(!PhoneCalibrationGate.ready(gate.passedAt(),now)){status.setText("校准过期，请重新校准");complete.setEnabled(false);return;}
        setResult(RESULT_OK,new Intent().putExtra("passed_mono_ns",gate.passedAt()));finish();
    }
    private void stopSensors(){
        registered=false;handler.removeCallbacks(tick);if(sm!=null)sm.unregisterListener(this);getWindow().clearFlags(WindowManager.LayoutParams.FLAG_KEEP_SCREEN_ON);
    }
    @Override public void onSensorChanged(SensorEvent e){
        if(!registered)return;
        int k;
        switch(e.sensor.getType()){
        case Sensor.TYPE_ACCELEROMETER:k=0;break;
        case Sensor.TYPE_GYROSCOPE:k=1;break;
        case Sensor.TYPE_MAGNETIC_FIELD:k=2;magAccuracy=e.accuracy;break;
        case Sensor.TYPE_ROTATION_VECTOR:k=3;rotAccuracy=e.accuracy;break;
        default:return;
        }
        if(k==3){float[] q=new float[4];SensorManager.getQuaternionFromVector(q,e.values);values[k]=new double[]{q[0],q[1],q[2],q[3]};}
        else values[k]=new double[]{e.values[0],e.values[1],e.values[2]};
        times[k]=e.timestamp;
    }
    @Override public void onAccuracyChanged(Sensor s,int accuracy){
        if(s.getType()==Sensor.TYPE_MAGNETIC_FIELD)magAccuracy=accuracy;else if(s.getType()==Sensor.TYPE_ROTATION_VECTOR)rotAccuracy=accuracy;
    }
    @Override protected void onPause(){super.onPause();stopSensors();gate.reset();complete.setEnabled(false);status.setText("校准中断，请重新校准。");}
    @Override protected void onDestroy(){stopSensors();super.onDestroy();}
}
