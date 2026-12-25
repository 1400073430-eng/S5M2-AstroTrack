package org.astrotrack.recorder;

import android.app.Activity;
import android.app.AlertDialog;
import android.content.Intent;
import android.hardware.Sensor;
import android.hardware.SensorEvent;
import android.hardware.SensorEventListener;
import android.hardware.SensorManager;
import android.net.Uri;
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
import org.json.JSONException;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.util.UUID;

/** Foreground-only sensor acquisition. No camera, GPS, network or background service. */
public final class MainActivity extends Activity implements SensorEventListener {
    private static final int SAVE_REQUEST=101, MAX_SAMPLES=15000, SAMPLE_US=20000;
    private static final long MAX_TIME_NS=120_000_000_000L;
    private SensorManager manager;
    private Sensor rotation;
    private TextView status;
    private Button start, stop, save;
    private JSONObject session;
    private JSONArray samples, anchors;
    private long recordingStart, previous;
    private boolean collecting=false, exportPending=false, saved=false;
    private final Handler handler=new Handler(Looper.getMainLooper());
    private final Runnable timeout=()->finishCapture("time_cap");

    @Override public void onCreate(Bundle state) {
        super.onCreate(state);
        manager=(SensorManager)getSystemService(SENSOR_SERVICE);
        rotation=manager.getDefaultSensor(Sensor.TYPE_ROTATION_VECTOR);
        LinearLayout root=new LinearLayout(this);
        root.setOrientation(LinearLayout.VERTICAL);
        root.setPadding(24,24,24,24);
        TextView intro=new TextView(this);
        intro.setText("AstroTrack 姿态记录 v0.5\n此离线记录功能仅前台记录旋转向量与时间戳，不使用定位或网络。实时联调另有授权 GPS 与后台前台服务；不控制相机。\n原始磁北数据，未经独立校准。停止后手动保存 JSON。");
        root.addView(intro);
        status=new TextView(this);root.addView(status);
        start=new Button(this);start.setText("开始记录");root.addView(start);
        stop=new Button(this);stop.setText("停止");root.addView(stop);
        save=new Button(this);save.setText("保存 JSON");root.addView(save);
        Button clock=new Button(this);clock.setText("手机时钟与GNSS测试");root.addView(clock);
        clock.setOnClickListener(v->{if(!collecting)startActivity(new Intent(this,ClockActivity.class));});
        Button live=new Button(this);live.setText("实时局域网联调");root.addView(live);
        live.setOnClickListener(v->{if(!collecting)startActivity(new Intent(this,LiveActivity.class));});
        setContentView(root);
        start.setOnClickListener(v->{
            if(session!=null&&samples!=null&&samples.length()>0&&!saved)
                new AlertDialog.Builder(this).setMessage("已有未保存记录，开始新记录会丢弃它。").setNegativeButton("取消",null).setPositiveButton("开始新记录",(d,w)->begin()).show();
            else begin();
        });
        stop.setOnClickListener(v->finishCapture("user_stop"));
        save.setOnClickListener(v->chooseFile());
        refresh(rotation==null?"没有 TYPE_ROTATION_VECTOR 传感器":"等待开始");
    }

    private void refresh(String note) {
        status.setText(note+"\n样本："+(samples==null?0:samples.length()));
        start.setEnabled(rotation!=null&&!collecting&&!exportPending);
        stop.setEnabled(collecting);
        save.setEnabled(!collecting&&!exportPending&&session!=null&&samples!=null&&samples.length()>=2);
    }

    private JSONObject anchor() throws JSONException {
        long before=SystemClock.elapsedRealtimeNanos();
        long milliseconds=System.currentTimeMillis();
        long after=SystemClock.elapsedRealtimeNanos();
        return new JSONObject().put("mono_before_ns",Long.toString(before))
                .put("mono_after_ns",Long.toString(after))
                .put("utc_ns",Long.toString(Math.multiplyExact(milliseconds,1_000_000L)));
    }

    private void begin() {
        if (collecting||exportPending||rotation==null)return;
        try {
            session=new JSONObject().put("format","astrotrack_android_raw_v1")
                    .put("clock","elapsedRealtimeNanos").put("sensor","TYPE_ROTATION_VECTOR")
                    .put("frame","phone_to_enu_magnetic").put("quaternion_order","wxyz")
                    .put("session_id",UUID.randomUUID().toString());
            samples=new JSONArray(); anchors=new JSONArray();saved=false;
            anchors.put(anchor());
            session.put("samples",samples).put("anchors",anchors).put("stop_reason","recording");
            previous=-1;recordingStart=SystemClock.elapsedRealtimeNanos();
            collecting=manager.registerListener(this,rotation,SAMPLE_US,0);
            if(collecting){getWindow().addFlags(WindowManager.LayoutParams.FLAG_KEEP_SCREEN_ON);handler.postDelayed(timeout,120000L);}
            else session.put("stop_reason","error");
            refresh(collecting?"记录中（最多120秒）":"无法注册传感器");
        } catch(Exception e){collecting=false;refresh("创建记录失败："+e.getClass().getSimpleName());}
    }

    @Override public void onSensorChanged(SensorEvent event) {
        if(!collecting||event.sensor.getType()!=Sensor.TYPE_ROTATION_VECTOR)return;
        long callback=SystemClock.elapsedRealtimeNanos();
        if(callback-recordingStart>=MAX_TIME_NS){finishCapture("time_cap");return;}
        if(event.timestamp<=previous){finishCapture("error");return;}
        try {
            float[] q=new float[4];
            SensorManager.getQuaternionFromVector(q,event.values);
            JSONArray values=new JSONArray();
            for(float v:q) {
                if(!Float.isFinite(v)){finishCapture("error");return;}
                values.put((double)v);
            }
            JSONObject s=new JSONObject().put("sensor_mono_ns",Long.toString(event.timestamp))
                    .put("callback_mono_ns",Long.toString(callback)).put("quaternion_wxyz",values)
                    .put("sensor_accuracy",event.accuracy);
            if(event.values.length>=5 && Float.isFinite(event.values[4]) && event.values[4]>=0)
                s.put("heading_accuracy_rad",(double)event.values[4]);
            else s.put("heading_accuracy_rad",JSONObject.NULL);
            samples.put(s);previous=event.timestamp;
            if(samples.length()>=MAX_SAMPLES)finishCapture("sample_cap");
            else if(samples.length()%25==0)refresh("记录中");
        } catch(JSONException e){finishCapture("error");}
    }
    @Override public void onAccuracyChanged(Sensor sensor,int accuracy) {}

    private void finishCapture(String reason) {
        if(!collecting)return;
        collecting=false;handler.removeCallbacks(timeout);manager.unregisterListener(this);
        getWindow().clearFlags(WindowManager.LayoutParams.FLAG_KEEP_SCREEN_ON);
        try {anchors.put(anchor());session.put("stop_reason",reason);}
        catch(Exception e){try{session.put("stop_reason","error");}catch(JSONException ignored){}}
        refresh("已停止（"+reason+"），请保存");
    }

    @Override protected void onPause(){super.onPause();finishCapture("activity_paused");}
    @Override protected void onDestroy(){finishCapture("activity_paused");super.onDestroy();}

    private void chooseFile() {
        if(collecting||exportPending||session==null||samples.length()<2)return;
        Intent intent=new Intent(Intent.ACTION_CREATE_DOCUMENT);
        intent.setType("application/json");intent.addCategory(Intent.CATEGORY_OPENABLE);
        intent.putExtra(Intent.EXTRA_TITLE,"astrotrack-raw.json");
        exportPending=true;refresh("请选择本地保存位置");
        try {startActivityForResult(intent,SAVE_REQUEST);}
        catch(Exception e){exportPending=false;refresh("无法打开文件选择器");}
    }

    @Override protected void onActivityResult(int request,int result,Intent data) {
        super.onActivityResult(request,result,data);
        if(request!=SAVE_REQUEST)return;
        exportPending=false;
        if(result!=RESULT_OK||data==null||data.getData()==null){refresh("未保存");return;}
        Uri target=data.getData();
        try(OutputStream out=getContentResolver().openOutputStream(target,"w")){
            if(out==null)throw new IllegalStateException("no output");
            out.write(session.toString().getBytes(StandardCharsets.UTF_8));out.flush();
            saved=true;refresh("JSON 已保存");
        }catch(Exception e){refresh("保存失败："+e.getClass().getSimpleName());}
    }
}
