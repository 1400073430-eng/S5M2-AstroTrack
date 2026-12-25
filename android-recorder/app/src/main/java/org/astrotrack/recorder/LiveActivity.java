package org.astrotrack.recorder;

import android.app.Activity;
import android.hardware.Sensor;
import android.hardware.SensorEvent;
import android.hardware.SensorEventListener;
import android.hardware.SensorManager;
import android.os.Build;
import android.os.Bundle;
import android.os.Handler;
import android.os.Looper;
import android.os.SystemClock;
import android.view.WindowManager;
import android.widget.Button;
import android.widget.EditText;
import android.widget.LinearLayout;
import android.widget.TextView;
import org.json.JSONArray;
import org.json.JSONObject;
import java.net.HttpURLConnection;
import java.net.URL;
import java.io.ByteArrayOutputStream;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.util.UUID;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;

/** User-initiated local, foreground-only, no location coordinates or camera control. */
public final class LiveActivity extends Activity implements SensorEventListener {
    private SensorManager sm; private Sensor rotation;
    private TextView status; private EditText address,key; private Button connect,stop,calibrate;
    private static final int CALIBRATION_REQUEST=301; private long calibratedAt=-1;
    private final Handler handler=new Handler(Looper.getMainLooper());
    private ExecutorService executor; private volatile boolean running=false;
    private volatile HttpURLConnection connection; private volatile int generation=0;
    private final Object sampleLock=new Object();
    private Sample latest; private static final class Sample {
        final long event,callback;final float[] q;final int accuracy;
        Sample(long e,long c,float[] q,int a){event=e;callback=c;this.q=q;accuracy=a;}
    }
    private static String n(long v){return Long.toString(v);}
    // Only literal addresses in the RFC1918 private IPv4 ranges.
    private static boolean localIp(String value) {
        String[] p=value.split("\\.",-1);if(p.length!=4)return false;int[] a=new int[4];
        try{for(int i=0;i<4;i++){if(!p[i].matches("0|[1-9][0-9]{0,2}"))return false;a[i]=Integer.parseInt(p[i]);if(a[i]>255)return false;}}
        catch(Exception e){return false;}
        return a[0]==10||(a[0]==172&&a[1]>=16&&a[1]<=31)||(a[0]==192&&a[1]==168);
    }
    @Override public void onCreate(Bundle b){
        super.onCreate(b);
        sm=(SensorManager)getSystemService(SENSOR_SERVICE);rotation=sm.getDefaultSensor(Sensor.TYPE_ROTATION_VECTOR);
        LinearLayout root=new LinearLayout(this);root.setOrientation(LinearLayout.VERTICAL);root.setPadding(24,24,24,24);
        TextView intro=new TextView(this);intro.setText("AstroTrack 实时联调 v0.4\n手机与电脑连同一个可信Wi-Fi，仅将姿态、时间发送给你输入的内网地址。局域网HTTP不加密，不使用公网，不传坐标，不控制相机。");
        root.addView(intro);
        address=new EditText(this);address.setSingleLine();address.setHint("电脑IPv4，例如192.168.1.20");root.addView(address);
        key=new EditText(this);key.setSingleLine();key.setHint("电脑显示的16位配对码");root.addView(key);
        calibrate=new Button(this);calibrate.setText("1. 强制手机校准");root.addView(calibrate);
        connect=new Button(this);connect.setText("2. 启动仿真跟踪");root.addView(connect);
        stop=new Button(this);stop.setText("断开");root.addView(stop);
        status=new TextView(this);root.addView(status);setContentView(root);
        calibrate.setOnClickListener(v->{calibratedAt=-1;startActivityForResult(new android.content.Intent(this,CalibrationActivity.class),CALIBRATION_REQUEST);});
        connect.setOnClickListener(v->begin());stop.setOnClickListener(v->finishLink("手动断开"));
        refresh(rotation==null?"没有姿态传感器":"未连接，请先校准");
    }
    private void refresh(String s){status.setText(s);connect.setEnabled(!running&&rotation!=null&&PhoneCalibrationGate.ready(calibratedAt,SystemClock.elapsedRealtimeNanos()));calibrate.setEnabled(!running);stop.setEnabled(running);address.setEnabled(!running);key.setEnabled(!running);}
    @Override protected void onActivityResult(int request,int result,android.content.Intent data){
        super.onActivityResult(request,result,data);
        if(request==CALIBRATION_REQUEST){calibratedAt=result==RESULT_OK&&data!=null?data.getLongExtra("passed_mono_ns",-1):-1;refresh(PhoneCalibrationGate.ready(calibratedAt,SystemClock.elapsedRealtimeNanos())?"手机校准通过（仅仿真），请启动发送":"校准未通过，必须重新校准");}
    }
    private void begin(){
        if(!PhoneCalibrationGate.ready(calibratedAt,SystemClock.elapsedRealtimeNanos())){calibratedAt=-1;refresh("请先完成校准");return;}
        String host=address.getText().toString().trim(),token=key.getText().toString().trim();
        if(!localIp(host)||!token.matches("[0-9a-fA-F]{16}")){refresh("请输入电脑的私有IPv4地址及16位配对码");return;}
        synchronized(sampleLock){latest=null;}
        if(!sm.registerListener(this,rotation,20000,0)){refresh("姿态传感器注册失败");return;}
        running=true;final int g=++generation;getWindow().addFlags(WindowManager.LayoutParams.FLAG_KEEP_SCREEN_ON);
        refresh("正在配对");executor=Executors.newSingleThreadExecutor();executor.execute(()->sendLoop(host,token.toLowerCase(java.util.Locale.ROOT),g));
    }
    private void sendLoop(String host,String token,int g){
        final String session=UUID.randomUUID().toString();long seq=0;int fail=0;JSONObject prior=null;
        while(running&&generation==g&&!Thread.currentThread().isInterrupted()){
            long iteration=SystemClock.elapsedRealtimeNanos();
            Sample s; synchronized(sampleLock){s=latest;}
            if(s==null){SystemClock.sleep(100);continue;}
            HttpURLConnection conn=null;
            try{
                JSONObject p=new JSONObject().put("format","astrotrack_live_v1").put("session",session).put("seq",++seq)
                    .put("event_ns",n(s.event)).put("callback_ns",n(s.callback)).put("accuracy",s.accuracy)
                    .put("q_wxyz",new JSONArray().put((double)s.q[0]).put((double)s.q[1]).put((double)s.q[2]).put((double)s.q[3]));
                if(prior!=null)p.put("prior_ack",prior);
                long before=SystemClock.elapsedRealtimeNanos(),utc=System.currentTimeMillis(),after=SystemClock.elapsedRealtimeNanos();
                p.put("wall_before_ns",n(before)).put("wall_after_ns",n(after)).put("wall_utc_ms",n(utc));
                if(Build.VERSION.SDK_INT>=29){
                    try{long ga=SystemClock.elapsedRealtimeNanos();long gu=SystemClock.currentGnssTimeClock().millis();long gb=SystemClock.elapsedRealtimeNanos();
                        p.put("gnss_clock",new JSONObject().put("before_ns",n(ga)).put("after_ns",n(gb)).put("utc_ms",n(gu)));}catch(Exception ignored){}
                }
                long t0=SystemClock.elapsedRealtimeNanos();p.put("send_ns",n(t0));
                byte[] bytes=p.toString().getBytes(StandardCharsets.UTF_8);
                conn=(HttpURLConnection)new URL("http://"+host+":8765/telemetry").openConnection(java.net.Proxy.NO_PROXY);
                connection=conn;conn.setInstanceFollowRedirects(false);conn.setConnectTimeout(1500);conn.setReadTimeout(1500);
                conn.setRequestMethod("POST");conn.setDoOutput(true);conn.setRequestProperty("Content-Type","application/json");
                conn.setRequestProperty("X-AstroTrack-Pair",token);conn.setFixedLengthStreamingMode(bytes.length);
                try(OutputStream out=conn.getOutputStream()){out.write(bytes);}
                if(conn.getResponseCode()!=200)throw new IllegalStateException("HTTP "+conn.getResponseCode());
                ByteArrayOutputStream body=new ByteArrayOutputStream();try(InputStream in=conn.getInputStream()){
                    byte[] b=new byte[512];int c;while((c=in.read(b))!=-1){if(body.size()+c>2048)throw new IllegalStateException("reply too large");body.write(b,0,c);}
                }
                long t3=SystemClock.elapsedRealtimeNanos();JSONObject reply=new JSONObject(body.toString("UTF-8"));
                if(reply.getLong("seq")!=seq)throw new IllegalStateException("wrong ack");
                prior=new JSONObject().put("seq",seq).put("client_receive_ns",n(t3));
                final long count=seq; final double rtt=(t3-t0)/1e6;
                handler.post(()->{if(running&&generation==g)refresh("已连接，包 #"+count+"\n往返耗时："+String.format(java.util.Locale.US,"%.1f",rtt)+" ms\n转动手机，电脑端实时更新");});fail=0;
            }catch(Exception e){
                prior=null;fail++;final int f=fail;handler.post(()->{if(running&&generation==g)refresh("等待重连，失败 "+f+" 次。检查IP、配对码、Wi-Fi和VPN的局域网许可。");});
                if(fail>=10){handler.post(()->{if(generation==g)finishLink("连续10次失败，已停止；检查连接再重试");});break;}
            }finally{if(conn!=null)conn.disconnect();if(generation==g)connection=null;}
            long elapsed=(SystemClock.elapsedRealtimeNanos()-iteration)/1_000_000;
            SystemClock.sleep(Math.max(20,(fail>0?500:200)-elapsed));
        }
    }
    @Override public void onSensorChanged(SensorEvent e){
        if(!running||e.sensor.getType()!=Sensor.TYPE_ROTATION_VECTOR)return;
        long cb=SystemClock.elapsedRealtimeNanos();float[] q=new float[4];SensorManager.getQuaternionFromVector(q,e.values);
        for(float x:q)if(!Float.isFinite(x))return;
        synchronized(sampleLock){latest=new Sample(e.timestamp,cb,q,e.accuracy);}
    }
    @Override public void onAccuracyChanged(Sensor s,int a){}
    private void finishLink(String message){
        calibratedAt=-1;
        if(running){running=false;++generation;sm.unregisterListener(this);HttpURLConnection c=connection;if(c!=null)c.disconnect();
            if(executor!=null)executor.shutdownNow();getWindow().clearFlags(WindowManager.LayoutParams.FLAG_KEEP_SCREEN_ON);}
        refresh(message);
    }
    @Override protected void onPause(){super.onPause();finishLink("离开前台，已断开");}
    @Override protected void onDestroy(){finishLink("已关闭");super.onDestroy();}
}
