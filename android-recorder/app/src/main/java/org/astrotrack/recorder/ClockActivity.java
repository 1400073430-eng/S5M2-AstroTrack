package org.astrotrack.recorder;

import android.Manifest;
import android.app.Activity;
import android.app.AlertDialog;
import android.content.Intent;
import android.content.pm.PackageManager;
import android.hardware.Sensor;
import android.hardware.SensorEvent;
import android.hardware.SensorEventListener;
import android.hardware.SensorManager;
import android.location.GnssClock;
import android.location.GnssMeasurementsEvent;
import android.location.Location;
import android.location.LocationListener;
import android.location.LocationManager;
import android.os.Build;
import android.os.Bundle;
import android.os.Handler;
import android.os.Looper;
import android.os.SystemClock;
import android.view.WindowManager;
import android.widget.Button;
import android.widget.LinearLayout;
import android.widget.TextView;
import org.json.JSONArray;
import org.json.JSONObject;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.util.UUID;

/** Foreground diagnostic; never saves coordinates, raw satellite observations, or device ID. */
public final class ClockActivity extends Activity implements SensorEventListener {
    private static final int ASK_LOCATION=201,SAVE=202;
    private final Handler handler=new Handler(Looper.getMainLooper());
    private LocationManager lm;
    private SensorManager sm;
    private Sensor rotation;
    private JSONObject session;
    private JSONArray clocks,fixes,gnss,sensors;
    private boolean collecting=false,saved=false,exportPending=false;
    private long startNs,lastSensorNs;
    private int duration=120,pendingDuration=120,gnssStatus=-1;
    private Button shortRun,longRun,stop,save;
    private TextView display;
    private static String n(long v){return Long.toString(v);}
    private static Object finite(double v){return Double.isFinite(v)&&v>=0?v:JSONObject.NULL;}
    private final Runnable pulse=new Runnable(){public void run(){
        if(!collecting)return;
        try{anchor();}catch(Exception ex){finishCapture("record_error");return;}
        if(SystemClock.elapsedRealtimeNanos()-startNs>=duration*1_000_000_000L){finishCapture("time_cap");return;}
        refresh("记录中");handler.postDelayed(this,1000);
    }};
    private final LocationListener gps=new LocationListener(){
        @Override public void onLocationChanged(Location l){
            if(!collecting)return;
            long cb=SystemClock.elapsedRealtimeNanos();
            try{
                // Deliberately read only clock fields, never latitude, longitude, altitude or speed.
                JSONObject o=new JSONObject().put("provider",l.getProvider())
                    .put("fix_mono_ns",n(l.getElapsedRealtimeNanos()))
                    .put("callback_mono_ns",n(cb)).put("fix_utc_ms",n(l.getTime()))
                    .put("mock",Build.VERSION.SDK_INT>=31?l.isMock():l.isFromMockProvider());
                if(Build.VERSION.SDK_INT>=29 && l.hasElapsedRealtimeUncertaintyNanos())
                    o.put("mono_uncertainty_ns_1sigma",finite(l.getElapsedRealtimeUncertaintyNanos()));
                else o.put("mono_uncertainty_ns_1sigma",JSONObject.NULL);
                if(fixes.length()<1200)fixes.put(o);
            }catch(Exception ex){finishCapture("record_error");}
        }
        @Override public void onProviderEnabled(String provider){}
        @Override public void onProviderDisabled(String provider){}
        @Override public void onStatusChanged(String provider,int status,Bundle extras){}
    };
    private final GnssMeasurementsEvent.Callback measurements=new GnssMeasurementsEvent.Callback(){
        @Override public void onStatusChanged(int status){gnssStatus=status;}
        @Override public void onGnssMeasurementsReceived(GnssMeasurementsEvent e){
            if(!collecting)return;
            long cb=SystemClock.elapsedRealtimeNanos();
            try{
                GnssClock c=e.getClock();
                JSONObject o=new JSONObject().put("callback_mono_ns",n(cb))
                    .put("time_ns",n(c.getTimeNanos())).put("discontinuity_count",c.getHardwareClockDiscontinuityCount())
                    .put("full_bias_ns",c.hasFullBiasNanos()?n(c.getFullBiasNanos()):JSONObject.NULL)
                    .put("bias_ns",c.hasBiasNanos()&&Double.isFinite(c.getBiasNanos())?c.getBiasNanos():JSONObject.NULL)
                    .put("bias_uncertainty_ns_1sigma",c.hasBiasUncertaintyNanos()?finite(c.getBiasUncertaintyNanos()):JSONObject.NULL)
                    .put("time_uncertainty_ns_1sigma",c.hasTimeUncertaintyNanos()?finite(c.getTimeUncertaintyNanos()):JSONObject.NULL)
                    .put("leap_seconds",c.hasLeapSecond()?c.getLeapSecond():JSONObject.NULL);
                if(Build.VERSION.SDK_INT>=29){
                    o.put("clock_mono_ns",c.hasElapsedRealtimeNanos()?n(c.getElapsedRealtimeNanos()):JSONObject.NULL);
                    o.put("clock_mono_uncertainty_ns_1sigma",c.hasElapsedRealtimeUncertaintyNanos()?finite(c.getElapsedRealtimeUncertaintyNanos()):JSONObject.NULL);
                }else{o.put("clock_mono_ns",JSONObject.NULL);o.put("clock_mono_uncertainty_ns_1sigma",JSONObject.NULL);}
                if(gnss.length()<1200)gnss.put(o);
            }catch(Exception ex){finishCapture("record_error");}
        }
    };
    @Override public void onCreate(Bundle b){
        super.onCreate(b);
        lm=(LocationManager)getSystemService(LOCATION_SERVICE);
        sm=(SensorManager)getSystemService(SENSOR_SERVICE);
        rotation=sm.getDefaultSensor(Sensor.TYPE_ROTATION_VECTOR);
        LinearLayout root=new LinearLayout(this);root.setOrientation(LinearLayout.VERTICAL);root.setPadding(24,24,24,24);
        TextView intro=new TextView(this);
        intro.setText("AstroTrack 手机时钟诊断 v0.2\n开启手机定位，尽量靠近开阔天空。此测试只记录时钟及传感器时间戳，不记录坐标、照片、账号或设备编号，不联网、不后台上传。定位权限用于GNSS授时。测试完成后手动保存JSON。");
        root.addView(intro);display=new TextView(this);root.addView(display);
        shortRun=new Button(this);shortRun.setText("开始120秒");root.addView(shortRun);
        longRun=new Button(this);longRun.setText("开始300秒");root.addView(longRun);
        stop=new Button(this);stop.setText("停止");root.addView(stop);
        save=new Button(this);save.setText("保存时钟JSON");root.addView(save);
        setContentView(root);
        shortRun.setOnClickListener(v->request(120));longRun.setOnClickListener(v->request(300));
        stop.setOnClickListener(v->finishCapture("user_stop"));save.setOnClickListener(v->export());
        refresh("待开始");
    }
    private void refresh(String message){
        long sec=collecting?(SystemClock.elapsedRealtimeNanos()-startNs)/1_000_000_000L:0;
        display.setText(message+"\n时长 "+sec+" / "+duration+" 秒\n时钟 "+len(clocks)+" | GPS时刻 "+len(fixes)+" | GNSS钟 "+len(gnss)+" | 传感器 "+len(sensors));
        shortRun.setEnabled(!collecting&&!exportPending);longRun.setEnabled(!collecting&&!exportPending);
        stop.setEnabled(collecting);save.setEnabled(!collecting&&!exportPending&&session!=null&&len(clocks)>1);
    }
    private int len(JSONArray a){return a==null?0:a.length();}
    private void request(int seconds){
        if(collecting||exportPending)return;
        if(session!=null&&!saved){new AlertDialog.Builder(this).setMessage("已有未保存记录，继续将覆盖这次记录。").setNegativeButton("取消",null).setPositiveButton("继续",(d,w)->permission(seconds)).show();}
        else permission(seconds);
    }
    private void permission(int seconds){
        pendingDuration=seconds;
        if(checkSelfPermission(Manifest.permission.ACCESS_FINE_LOCATION)!=PackageManager.PERMISSION_GRANTED)
            requestPermissions(new String[]{Manifest.permission.ACCESS_FINE_LOCATION,Manifest.permission.ACCESS_COARSE_LOCATION},ASK_LOCATION);
        else begin(seconds,true);
    }
    @Override public void onRequestPermissionsResult(int request,String[] names,int[] grants){
        super.onRequestPermissionsResult(request,names,grants);
        if(request==ASK_LOCATION)begin(pendingDuration,checkSelfPermission(Manifest.permission.ACCESS_FINE_LOCATION)==PackageManager.PERMISSION_GRANTED);
    }
    private void begin(int seconds,boolean fine){
        if(collecting)return;
        try{
            duration=seconds;startNs=SystemClock.elapsedRealtimeNanos();lastSensorNs=-1;gnssStatus=-1;
            clocks=new JSONArray();fixes=new JSONArray();gnss=new JSONArray();sensors=new JSONArray();saved=false;
            session=new JSONObject().put("format","astrotrack_phone_clock_v1")
                .put("session_id",UUID.randomUUID().toString()).put("android_api",Build.VERSION.SDK_INT)
                .put("clock","elapsedRealtimeNanos").put("duration_target_s",seconds)
                .put("start_mono_ns",n(startNs)).put("fine_location_granted",fine)
                .put("clocks",clocks).put("gps_fixes",fixes).put("gnss_clocks",gnss).put("sensor_timing",sensors)
                .put("stop_reason","recording");
            collecting=true;getWindow().addFlags(WindowManager.LayoutParams.FLAG_KEEP_SCREEN_ON);
            boolean gpsRequested=false,rawRequested=false;
            if(fine){
                try{lm.requestLocationUpdates(LocationManager.GPS_PROVIDER,1000,0,gps,Looper.getMainLooper());gpsRequested=true;}catch(Exception ignored){}
                try{rawRequested=lm.registerGnssMeasurementsCallback(measurements,handler);}catch(Exception ignored){}
            }
            session.put("gps_requested",gpsRequested).put("raw_gnss_callback_registered",rawRequested);
            session.put("sensor_registered",rotation!=null&&sm.registerListener(this,rotation,20000,0));
            handler.post(pulse);
        }catch(Exception ex){finishCapture("record_error");}
    }
    private interface TimeRead{long millis();}
    private JSONObject bracket(TimeRead source) throws Exception{
        long a=SystemClock.elapsedRealtimeNanos();
        try{
            long utc=source.millis();long b=SystemClock.elapsedRealtimeNanos();
            return new JSONObject().put("before_ns",n(a)).put("after_ns",n(b)).put("utc_ms",n(utc));
        }catch(Exception ex){return new JSONObject().put("before_ns",n(a)).put("after_ns",n(SystemClock.elapsedRealtimeNanos())).put("utc_ms",JSONObject.NULL);}
    }
    private void anchor()throws Exception{
        JSONObject o=new JSONObject().put("wall",bracket(System::currentTimeMillis));
        if(Build.VERSION.SDK_INT>=29)o.put("gnss_api",bracket(()->SystemClock.currentGnssTimeClock().millis()));
        else o.put("gnss_api",JSONObject.NULL);
        if(Build.VERSION.SDK_INT>=33)o.put("network_api",bracket(()->SystemClock.currentNetworkTimeClock().millis()));
        else o.put("network_api",JSONObject.NULL);
        clocks.put(o);
    }
    @Override public void onSensorChanged(SensorEvent event){
        if(!collecting||event.sensor.getType()!=Sensor.TYPE_ROTATION_VECTOR||sensors.length()>=40000)return;
        long cb=SystemClock.elapsedRealtimeNanos();
        try{sensors.put(new JSONObject().put("event_mono_ns",n(event.timestamp)).put("callback_mono_ns",n(cb))
                .put("nonmonotonic",lastSensorNs>=event.timestamp).put("accuracy",event.accuracy));lastSensorNs=event.timestamp;}
        catch(Exception ex){finishCapture("record_error");}
    }
    @Override public void onAccuracyChanged(Sensor sensor,int accuracy){}
    private void finishCapture(String reason){
        if(!collecting)return;
        collecting=false;handler.removeCallbacks(pulse);sm.unregisterListener(this);
        try{lm.removeUpdates(gps);}catch(Exception ignored){}
        try{lm.unregisterGnssMeasurementsCallback(measurements);}catch(Exception ignored){}
        getWindow().clearFlags(WindowManager.LayoutParams.FLAG_KEEP_SCREEN_ON);
        try{session.put("end_mono_ns",n(SystemClock.elapsedRealtimeNanos())).put("stop_reason",reason).put("gnss_callback_status",gnssStatus);}
        catch(Exception ignored){}
        refresh("已结束："+reason+"，请保存");
    }
    @Override protected void onPause(){super.onPause();finishCapture("activity_paused");}
    @Override protected void onDestroy(){finishCapture("activity_destroyed");super.onDestroy();}
    private void export(){
        if(session==null||collecting||exportPending)return;
        Intent i=new Intent(Intent.ACTION_CREATE_DOCUMENT);i.setType("application/json");i.addCategory(Intent.CATEGORY_OPENABLE);i.putExtra(Intent.EXTRA_TITLE,"astrotrack-phone-clock.json");
        exportPending=true;refresh("选择保存位置");
        try{startActivityForResult(i,SAVE);}catch(Exception e){exportPending=false;refresh("无法打开文件选择器");}
    }
    @Override protected void onActivityResult(int request,int result,Intent data){
        super.onActivityResult(request,result,data);
        if(request!=SAVE)return;exportPending=false;
        if(result!=RESULT_OK||data==null||data.getData()==null){refresh("未保存");return;}
        try(OutputStream out=getContentResolver().openOutputStream(data.getData(),"w")){
            if(out==null)throw new IllegalStateException("no output");
            out.write(session.toString().getBytes(StandardCharsets.UTF_8));out.flush();saved=true;refresh("已保存，请把JSON发回对话。");
        }catch(Exception ex){refresh("保存失败");}
    }
}
