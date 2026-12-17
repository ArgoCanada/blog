
import pandas as pd

df = pd.read_csv('canada_deployments.csv')
serial_map = pd.read_csv('serial_info.csv').set_index('serial_prefix')
program_map = pd.read_csv('program_info.csv').set_index('institute')

# NKE floats only, write APEX interpreter later
df = df.loc[df.STATUS == 'CONFIRMED']
df['SERIAL NUMBER'] = [sn if len(sn.split('-')) > 1 else f'TWR-{sn}' for sn in df['SERIAL NUMBER']]
df = df.drop(['STATUS', 'MODEL', 'MODEL_DETAIL', 'BASIN'], axis=1)
df['MODEL'] = [serial_map.loc[s.split('-')[0], 'model'] for s in df['SERIAL NUMBER']]
df['PROGRAM'] = [program_map.loc[inst, 'program'] for inst in df['INSTITUTE']]
df['SENSOR_MODEL'] = [serial_map.loc[s.split('-')[0], 'sensor_model'] for s in df['SERIAL NUMBER']]
df['SERIAL NUMBER'] = [sn.replace('TWR-', '') for sn in df['SERIAL NUMBER']]

df = df.sort_values(by=['DEPLOYMENT DATE'])
now = pd.Timestamp('now', tz='utc')
df.to_csv(f'OceanOps/canada_deployment_plan_{now.year}-{now.month:02d}-{now.day:02d}T{now.hour:02d}{now.minute:02d}{now.second:02d}.csv', index=False, float_format='%.16g')