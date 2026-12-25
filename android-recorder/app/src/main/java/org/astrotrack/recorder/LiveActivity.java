package org.astrotrack.recorder;
import android.app.Activity;
import android.Manifest;
import android.content.Intent;
import android.content.pm.PackageManager;
import android.os.Build;
import android.os.Bundle;
import android.os.Handler;
import android.os.Looper;
import android.os.SystemClock;
import android.widget.*;
/** UI requires fresh calibration; active explicitly-started session survives Activity pause. */
public final class LiveActivity extends Activity {
    private static final int CALIBRATION_REQUEST=301,GPS_REQUEST=302,NOTIFY_REQUEST=303;
    private long calibratedAt=-1;private boolean pending=false,wasActive=false;
    private TextView status;private EditText address,key;private Button connect,stop,calibrate,notifications;private CheckBox shareGps;
    private final Handler handler=new Handler(Looper.getMainLooper());
    private String localStatus="未连接，请先校准";
    private final Runnable update=new Runnable(){public void run(){refresh();handler.postDelayed(this,200);}};
    @Override public void onCreate(Bundle b){
        super.onCreate(b);
        LinearLayout root=new LinearLayout(this);root.setOrientation(LinearLayout.VERTICAL);root.setPadding(24,24,24,24);
        TextView intro=new TextView(this);intro.setText("AstroTrack 实时联调 v0.5\n在可信 Wi-Fi 发送姿态、时钟及经授权的 GPS，HTTP 未加密。通知栏常驻，可在后台继续或一键停止；不上传、不控制相机。");root.addView(intro);
        address=new EditText(this);address.setSingleLine();address.setHint("电脑私有 IPv4");root.addView(address);
        key=new EditText(this);key.setSingleLine();key.setHint("16位配对码");root.addView(key);
        shareGps=new CheckBox(this);shareGps.setText("共享精确 GPS（包括经纬度，仅可信局域网）");root.addView(shareGps);
        shareGps.setOnCheckedChangeListener((v,checked)->{if(checked&&checkSelfPermission(Manifest.permission.ACCESS_FINE_LOCATION)!=PackageManager.PERMISSION_GRANTED)requestPermissions(new String[]{Manifest.permission.ACCESS_COARSE_LOCATION,Manifest.permission.ACCESS_FINE_LOCATION},GPS_REQUEST);});
        notifications=new Button(this);notifications.setText("允许运行通知");root.addView(notifications);notifications.setOnClickListener(v->{if(Build.VERSION.SDK_INT>=33&&checkSelfPermission(Manifest.permission.POST_NOTIFICATIONS)!=PackageManager.PERMISSION_GRANTED)requestPermissions(new String[]{Manifest.permission.POST_NOTIFICATIONS},NOTIFY_REQUEST);else startActivity(new Intent(android.provider.Settings.ACTION_APP_NOTIFICATION_SETTINGS).putExtra(android.provider.Settings.EXTRA_APP_PACKAGE,getPackageName()));});
        calibrate=new Button(this);calibrate.setText("1. 强制手机校准");root.addView(calibrate);
        connect=new Button(this);connect.setText("2. 启动仿真跟踪（可后台）");root.addView(connect);
        stop=new Button(this);stop.setText("停止发送");root.addView(stop);status=new TextView(this);root.addView(status);ScrollView scroll=new ScrollView(this);scroll.addView(root);setContentView(scroll);
        calibrate.setOnClickListener(v->{calibratedAt=-1;startActivityForResult(new Intent(this,CalibrationActivity.class),CALIBRATION_REQUEST);});
        connect.setOnClickListener(v->begin());stop.setOnClickListener(v->{calibratedAt=-1;pending=false;localStatus="已请求停止";stopService(new Intent(this,LiveService.class));refresh();});
        refresh();
    }
    private boolean notificationReady(){return (Build.VERSION.SDK_INT<33||checkSelfPermission(Manifest.permission.POST_NOTIFICATIONS)==PackageManager.PERMISSION_GRANTED)&&getSystemService(android.app.NotificationManager.class).areNotificationsEnabled();}
    private void refresh(){
        boolean active=LiveService.active;if(active){wasActive=true;pending=false;calibratedAt=-1;}
        if(wasActive&&!active){wasActive=false;calibratedAt=-1;localStatus=LiveService.uiStatus;}
        boolean locked=active||pending;
        status.setText(active?LiveService.uiStatus:localStatus);
        connect.setEnabled(!locked&&PhoneCalibrationGate.ready(calibratedAt,SystemClock.elapsedRealtimeNanos())&&notificationReady());
        calibrate.setEnabled(!locked);stop.setEnabled(locked);address.setEnabled(!locked);key.setEnabled(!locked);shareGps.setEnabled(!locked);notifications.setEnabled(!locked&&!notificationReady());notifications.setVisibility(notificationReady()?android.view.View.GONE:android.view.View.VISIBLE);
    }
    @Override protected void onActivityResult(int request,int result,Intent data){super.onActivityResult(request,result,data);if(request==CALIBRATION_REQUEST){calibratedAt=result==RESULT_OK&&data!=null?data.getLongExtra("passed_mono_ns",-1):-1;localStatus=PhoneCalibrationGate.ready(calibratedAt,SystemClock.elapsedRealtimeNanos())?"手机校准通过（仅仿真），请启动发送":"校准未通过，必须重新校准";refresh();}}
    @Override public void onRequestPermissionsResult(int request,String[] permissions,int[] results){super.onRequestPermissionsResult(request,permissions,results);if(request==GPS_REQUEST&&checkSelfPermission(Manifest.permission.ACCESS_FINE_LOCATION)!=PackageManager.PERMISSION_GRANTED){shareGps.setChecked(false);localStatus="未授权精确 GPS，定位不共享";}if(request==NOTIFY_REQUEST&&!notificationReady())localStatus="必须允许运行通知才可后台发送";refresh();}
    private void begin(){
        if(LiveService.active||pending)return;
        if(!PhoneCalibrationGate.ready(calibratedAt,SystemClock.elapsedRealtimeNanos())){calibratedAt=-1;localStatus="请先完成校准";refresh();return;}
        if(!notificationReady()){localStatus="先允许运行通知";refresh();return;}
        String host=address.getText().toString().trim(),token=key.getText().toString().trim();
        if(!LiveService.isPrivateHost(host)||!token.matches("[0-9a-fA-F]{16}")){localStatus="请输入电脑的私有 IPv4及16位配对码";refresh();return;}
        boolean gps=shareGps.isChecked()&&checkSelfPermission(Manifest.permission.ACCESS_FINE_LOCATION)==PackageManager.PERMISSION_GRANTED;
        Intent intent=new Intent(this,LiveService.class).setAction(LiveService.START).putExtra("host",host).putExtra("token",token).putExtra("calibration",calibratedAt).putExtra("gps",gps);
        calibratedAt=-1;pending=true;localStatus="正在启动带通知的服务";
        try{startForegroundService(intent);}catch(RuntimeException e){pending=false;localStatus="服务启动失败，请重新校准";}
        handler.postDelayed(()->{if(!LiveService.active&&pending){pending=false;localStatus=LiveService.uiStatus;}refresh();},3000);refresh();
    }
    @Override protected void onResume(){super.onResume();handler.removeCallbacks(update);handler.post(update);}
    @Override protected void onPause(){super.onPause();calibratedAt=-1;handler.removeCallbacks(update);}
    @Override protected void onDestroy(){handler.removeCallbacksAndMessages(null);super.onDestroy();}
}
