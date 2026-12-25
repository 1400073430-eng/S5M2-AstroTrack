package org.astrotrack.recorder;

import android.app.Service;
import android.app.Notification;
import android.app.NotificationChannel;
import android.app.NotificationManager;
import android.app.PendingIntent;
import android.content.Intent;
import android.content.pm.ServiceInfo;
import android.os.IBinder;
import android.os.PowerManager;
import android.Manifest;
import android.content.pm.PackageManager;
import android.location.Location;
import android.location.LocationListener;
import android.location.LocationManager;
import android.widget.CheckBox;
import android.widget.ScrollView;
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

/** Explicit user-started, foreground-notified LAN session. No automatic restart. */
public final class LiveService extends Service implements SensorEventListener {
    static final String START="org.astrotrack.recorder.START_LIVE", STOP="org.astrotrack.recorder.STOP_LIVE";
    static volatile boolean active=false;
    static volatile String uiStatus="未连接，请先校准";
    private static final int NOTIFICATION_ID=501;
    private PowerManager.WakeLock wake;
    private SensorManager sm; private Sensor rotation;
    private LocationManager lm; private volatile Location fix; private volatile boolean gpsEnabled; private boolean gpsRequested;
    private final LocationListener gpsListener=new LocationListener(){public void onLocationChanged(Location l){if(gpsEnabled&&running)fix=new Location(l);} public void onProviderDisabled(String provider){fix=null;} public void onProviderEnabled(String provider){} public void onStatusChanged(String provider,int status,Bundle extras){}};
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
    static boolean isPrivateHost(String address){return localIp(address==null?"":address);}
    @Override public IBinder onBind(Intent i){return null;}
    @Override public int onStartCommand(Intent intent,int flags,int id){
        if(intent==null||STOP.equals(intent.getAction())){finishLink("已停止，需重新校准");return START_NOT_STICKY;}
        if(running)return START_NOT_STICKY;
        String host=intent.getStringExtra("host"),token=intent.getStringExtra("token");
        long calibration=intent.getLongExtra("calibration",-1);
        if(!START.equals(intent.getAction())||!PhoneCalibrationGate.ready(calibration,SystemClock.elapsedRealtimeNanos())||!isPrivateHost(host)||token==null||!token.matches("[0-9a-fA-F]{16}")){finishLink("无效启动，必须重新校准");return START_NOT_STICKY;}
        gpsRequested=intent.getBooleanExtra("gps",false);gpsEnabled=gpsRequested&&checkSelfPermission(Manifest.permission.ACCESS_FINE_LOCATION)==PackageManager.PERMISSION_GRANTED;
        lm=(LocationManager)getSystemService(LOCATION_SERVICE);
        boolean gpsOn=false;try{gpsOn=gpsEnabled&&lm!=null&&lm.isProviderEnabled(LocationManager.GPS_PROVIDER);}catch(Exception ignored){}
        if(!gpsOn)gpsEnabled=false;
        try{
            NotificationManager nm=(NotificationManager)getSystemService(NOTIFICATION_SERVICE);
            nm.createNotificationChannel(new NotificationChannel("astro_live","AstroTrack 实时联调",NotificationManager.IMPORTANCE_LOW));
            Notification notification=notification();
            if(Build.VERSION.SDK_INT>=29)startForeground(NOTIFICATION_ID,notification,ServiceInfo.FOREGROUND_SERVICE_TYPE_DATA_SYNC|(gpsEnabled?ServiceInfo.FOREGROUND_SERVICE_TYPE_LOCATION:0));
            else startForeground(NOTIFICATION_ID,notification);
        }catch(RuntimeException ex){finishLink("无法启动前台服务，检查通知及定位权限");return START_NOT_STICKY;}
        sm=(SensorManager)getSystemService(SENSOR_SERVICE);rotation=sm.getDefaultSensor(Sensor.TYPE_ROTATION_VECTOR);
        running=true;active=true;fix=null;latest=null;
        if(rotation==null||!sm.registerListener(this,rotation,20000,0)){finishLink("姿态传感器注册失败");return START_NOT_STICKY;}
        if(gpsEnabled)try{lm.requestLocationUpdates(LocationManager.GPS_PROVIDER,1000L,0f,gpsListener,Looper.getMainLooper());}catch(SecurityException|IllegalArgumentException ex){gpsEnabled=false;}
        PowerManager pm=(PowerManager)getSystemService(POWER_SERVICE);
        if(pm!=null){wake=pm.newWakeLock(PowerManager.PARTIAL_WAKE_LOCK,"AstroTrack:live");wake.setReferenceCounted(false);wake.acquire(2*60*60*1000L);}
        final int g=++generation;refresh("前台服务已启动，正在配对");
        handler.postDelayed(()->{if(running&&generation==g)finishLink("达到2小时会话上限，重新校准后可再次启动");},2*60*60*1000L);
        executor=Executors.newSingleThreadExecutor();executor.execute(()->sendLoop(host,token.toLowerCase(java.util.Locale.ROOT),g));
        return START_NOT_STICKY;
    }
    private Notification notification(){
        Intent open=new Intent(this,LiveActivity.class);open.addFlags(Intent.FLAG_ACTIVITY_SINGLE_TOP);
        PendingIntent view=PendingIntent.getActivity(this,1,open,PendingIntent.FLAG_UPDATE_CURRENT|PendingIntent.FLAG_IMMUTABLE);
        PendingIntent stop=PendingIntent.getService(this,2,new Intent(this,LiveService.class).setAction(STOP),PendingIntent.FLAG_UPDATE_CURRENT|PendingIntent.FLAG_IMMUTABLE);
        return new Notification.Builder(this,"astro_live").setSmallIcon(android.R.drawable.ic_menu_compass).setContentTitle("AstroTrack 局域网联调运行中")
          .setContentText(gpsEnabled?"姿态、时钟及授权GPS；点击停止":"姿态和时钟；点击停止").setOngoing(true).setOnlyAlertOnce(true).setContentIntent(view)
          .setVisibility(Notification.VISIBILITY_PRIVATE).addAction(new Notification.Action.Builder(android.R.drawable.ic_menu_close_clear_cancel,"停止",stop).build()).build();
    }
    private void refresh(String message){uiStatus=message;}
    private void sendLoop(String host,String token,int g){
        final String session=UUID.randomUUID().toString();long seq=0;int fail=0;JSONObject prior=null;
        while(running&&generation==g&&!Thread.currentThread().isInterrupted()){
            long iteration=SystemClock.elapsedRealtimeNanos();
            Sample s; synchronized(sampleLock){s=latest;}
            if(s==null||iteration-s.event>2_000_000_000L){handler.post(()->{if(running&&generation==g)refresh("等待新鲜姿态数据");});SystemClock.sleep(100);continue;}
            HttpURLConnection conn=null;
            try{
                JSONObject p=new JSONObject().put("format","astrotrack_live_v1").put("session",session).put("seq",++seq)
                    .put("event_ns",n(s.event)).put("callback_ns",n(s.callback)).put("accuracy",s.accuracy)
                    .put("q_wxyz",new JSONArray().put((double)s.q[0]).put((double)s.q[1]).put((double)s.q[2]).put((double)s.q[3]));
                p.put("app_version","0.5");if(prior!=null)p.put("prior_ack",prior);
                long before=SystemClock.elapsedRealtimeNanos(),utc=System.currentTimeMillis(),after=SystemClock.elapsedRealtimeNanos();
                p.put("wall_before_ns",n(before)).put("wall_after_ns",n(after)).put("wall_utc_ms",n(utc));
                String gnssText="未获取";String networkText="未获取";
                if(Build.VERSION.SDK_INT>=29){
                    try{long ga=SystemClock.elapsedRealtimeNanos();long gu=SystemClock.currentGnssTimeClock().millis();long gb=SystemClock.elapsedRealtimeNanos();
                        p.put("gnss_clock",new JSONObject().put("before_ns",n(ga)).put("after_ns",n(gb)).put("utc_ms",n(gu)));gnssText=java.time.Instant.ofEpochMilli(gu).toString();}catch(Exception ignored){}
                }
                if(Build.VERSION.SDK_INT>=33){try{long na=SystemClock.elapsedRealtimeNanos(),nu=SystemClock.currentNetworkTimeClock().millis(),nb=SystemClock.elapsedRealtimeNanos();p.put("network_clock",new JSONObject().put("before_ns",n(na)).put("after_ns",n(nb)).put("utc_ms",n(nu)));networkText=java.time.Instant.ofEpochMilli(nu).toString();}catch(Exception ignored){}}
                String gpsText=gpsEnabled?"等待 GPS 新鲜定位（建议室外）":(gpsRequested?"GPS未启用，停止后打开系统定位再校准":"未共享");
                Location l=fix;long sampleNow=SystemClock.elapsedRealtimeNanos();
                if(gpsEnabled&&l!=null&&!l.isFromMockProvider()&&l.hasAccuracy()&&l.getAccuracy()>0&&l.getAccuracy()<=100&&sampleNow>=l.getElapsedRealtimeNanos()&&sampleNow-l.getElapsedRealtimeNanos()<=5_000_000_000L){
                    JSONObject f=new JSONObject().put("provider","gps").put("lat_deg",l.getLatitude()).put("lon_deg",l.getLongitude()).put("horizontal_accuracy_m",(double)l.getAccuracy()).put("fix_utc_ms",n(l.getTime())).put("fix_mono_ns",n(l.getElapsedRealtimeNanos()));
                    if(l.hasAltitude())f.put("altitude_m",l.getAltitude());if(l.hasVerticalAccuracy())f.put("vertical_accuracy_m",(double)l.getVerticalAccuracyMeters());p.put("location",f);
                    gpsText=String.format(java.util.Locale.US,"已定位 %.6f°, %.6f° ±%.1fm",l.getLatitude(),l.getLongitude(),l.getAccuracy());}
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
                final String diagnostic="\nGPS: "+gpsText+"\n系统 UTC: "+java.time.Instant.ofEpochMilli(utc)+"\nGNSS UTC: "+gnssText+"\n网络 UTC: "+networkText+"\n单调时间 ns: "+t0;
                handler.post(()->{if(running&&generation==g)refresh("已连接，包 #"+count+"\n往返耗时："+String.format(java.util.Locale.US,"%.1f",rtt)+" ms\n转动手机，电脑端实时更新"+diagnostic);});fail=0;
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
        running=false;active=false;++generation;gpsEnabled=false;fix=null;latest=null;
        handler.removeCallbacksAndMessages(null);
        if(lm!=null)try{lm.removeUpdates(gpsListener);}catch(SecurityException ignored){}
        if(sm!=null)sm.unregisterListener(this);
        HttpURLConnection c=connection;if(c!=null)c.disconnect();connection=null;
        if(executor!=null){executor.shutdownNow();executor=null;}
        if(wake!=null&&wake.isHeld())wake.release();wake=null;
        refresh(message);stopForeground(STOP_FOREGROUND_REMOVE);stopSelf();
    }
    @Override public void onDestroy(){if(running||active)finishLink("服务已停止，需重新校准");super.onDestroy();}
}
