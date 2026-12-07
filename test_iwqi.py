"""IWQI数值回归：A13内插、默认权重、端部、缺项和等级边界。

运行：python -m unittest discover -s 灌溉水质分析工具包 -p test_iwqi.py -v
"""
import unittest
import numpy as np
import pandas as pd
import iqi_core as core


class IWQIRegression(unittest.TestCase):
    def score_values(self, scores, reference=None, upper=None):
        # 五项在第一内插段取相同q，综合值必须仍等于q，与权重无关。
        vals={}
        for key,bands in core._Q_BANDS.items():
            lo,hi,qmax,qmin=bands[0]
            vals[key]=pd.Series(lo+(100-np.array(scores))*(hi-lo)/15)
        meq=pd.DataFrame({k+'_meq':vals[k] for k in ['Na','Cl','HCO3']})
        return core.compute_iwqi(meq,vals['EC'],pd.DataFrame({'SAR':vals['SAR']}),
                                 reference_mask=reference,upper_bounds=upper)

    def test_original_weights_by_parameter(self):
        self.assertEqual(core._IWQI_W,{'EC':.211,'SAR':.189,'Na':.204,'Cl':.194,'HCO3':.202})
        self.assertAlmostEqual(sum(core._IWQI_W.values()),1)

    def test_a13_midpoints_and_shared_nodes(self):
        for key,bands in core._Q_BANDS.items():
            for lo,hi,qmax,qmin in bands:
                self.assertAlmostEqual(float(core._q_band([(lo+hi)/2],bands)[0]),(qmax+qmin)/2)
            self.assertAlmostEqual(core._q_band([bands[0][1]],bands)[0],85)
            self.assertAlmostEqual(core._q_band([bands[1][1]],bands)[0],60)
        self.assertAlmostEqual(core._q_band([1000],core._Q_BANDS['EC'])[0],76.6666666667)

    def test_high_tail_decreases_and_stays_in_low_band(self):
        for bands in core._Q_BANDS.values():
            u=bands[-1][1]
            q=core._q_band([u,1.5*u,2*u,3*u],bands,2*u)
            np.testing.assert_allclose(q,[35,17.5,0,0])

    def test_low_tail_project_convention_and_invalid_values(self):
        for bands in core._Q_BANDS.values():
            lo=bands[0][0]
            q=core._q_band([0,lo/2,lo,-1,np.nan,np.inf,-np.inf],bands)
            np.testing.assert_allclose(q[:3],[0,17.5,100])
            self.assertTrue(np.isnan(q[3:]).all())

    def test_degenerate_maximum_and_invalid_limits(self):
        b=core._Q_BANDS['EC']
        np.testing.assert_allclose(core._q_band([3000,3001],b,3000),[35,0])
        with self.assertRaises(ValueError): core._q_band([3000],b,2999)
        with self.assertRaises(ValueError): core._q_band([3000],b,np.inf)

    def test_weighted_score(self):
        scores=[100,99,97,95,91,86]
        out=self.score_values(scores)
        np.testing.assert_allclose(out['IWQI'],scores)
        np.testing.assert_allclose(out['IWQI_PCA本地'],scores,atol=1e-10)

    def test_all_five_class_boundaries(self):
        # 每项从三段/末档反解相同q，独立验证0、40、55、70、85的归属。
        scores=np.array([0,40,55,70,85,100.])
        values={}
        upper={}
        for key,bands in core._Q_BANDS.items():
            u=bands[-1][1]; upper[key]=2*u
            xs=[]
            for q in scores:
                if q<35: xs.append(2*u-q*u/35)
                else:
                    band=next(b for b in bands if b[3]<=q<=b[2])
                    lo,hi,qhi,qlo=band
                    xs.append(lo+(qhi-q)*(hi-lo)/(qhi-qlo))
            values[key]=pd.Series(xs)
        out=core.compute_iwqi(pd.DataFrame({k+'_meq':values[k] for k in ['Na','Cl','HCO3']}),
                              values['EC'],pd.DataFrame({'SAR':values['SAR']}),upper_bounds=upper)
        np.testing.assert_allclose(out['IWQI'],scores)
        self.assertEqual(out['IWQI_等级'].astype(str).tolist(),
                         ['SR 严重限制','SR 严重限制','HR 高限制','MR 中度限制','LR 低限制','NR 无限制'])

    def test_missing_input_remains_missing(self):
        out=self.score_values([99,98,97,96,95])
        meq=pd.DataFrame({'Na_meq':[2.1,np.nan],'Cl_meq':[2.,2.],'HCO3_meq':[1.2,1.2]})
        result=core.compute_iwqi(meq,pd.Series([500.,500.]),pd.DataFrame({'SAR':[2.5,2.5]}))
        self.assertTrue(np.isnan(result.loc[1,'IWQI']))
        self.assertTrue(pd.isna(result.loc[1,'IWQI_等级']))

    def test_reference_subset_and_saved_limits_reproduce(self):
        ref=pd.Series([True]*6+[False])
        a=self.score_values([99,98,97,96,95,94,86],reference=ref)
        b=self.score_values([99,98,97,96,95,94])
        np.testing.assert_allclose(a.attrs['pca_weights']['PCA本地权重'],b.attrs['pca_weights']['PCA本地权重'])
        self.assertTrue((a.attrs['scoring_limits']['参考行数']==6).all())
        limits=dict(zip(a.attrs['scoring_limits']['参数'],a.attrs['scoring_limits']['末档封闭上限M']))
        replay=self.score_values([99,98,97,96,95,94,86],reference=ref,upper=limits)
        np.testing.assert_allclose(a['IWQI'],replay['IWQI'])
        self.assertTrue((replay.attrs['scoring_limits']['端点来源']=='外部固定').all())

    def test_na_percent_includes_potassium(self):
        raw=pd.DataFrame({'Ca':[120.],'Mg':[36.],'Na':[230.],'K':[8.],
                          'HCO3':[244.],'CO3':[0.],'Cl':[319.],'SO4':[288.]})
        meq=core.to_meq(raw)
        idx=core.compute_indices(meq)
        expected=100*(meq['Na_meq']+meq['K_meq'])/(meq['Ca_meq']+meq['Mg_meq']+meq['Na_meq']+meq['K_meq'])
        np.testing.assert_allclose(idx['Na_pct'],expected)
        raw.loc[0,'Na']=np.nan
        self.assertTrue(np.isnan(core.to_meq(raw).loc[0,'Na_meq']))

    def test_pipeline_reference_scope_and_export_metadata(self):
        factors=np.array([.8,1.,1.2,1.4,1.6,3.])
        raw=pd.DataFrame({k:v*factors for k,v in {
            'Ca':40.08,'Mg':12.15,'Na':45.98,'K':3.91,'HCO3':183.06,
            'CO3':0.,'Cl':70.90,'SO4':4.803}.items()})
        raw['pH']=7.5
        raw['EC']= [400,500,600,700,800,10000]
        raw['水体类型']=['地下水']*5+['地表水']
        raw['IWQI参考样']=np.nan  # 整列空白须按水体类型识别，不应全排除。
        result=core.run_all(raw)
        ec_meta=result['iwqi_limits'].set_index('参数').loc['EC']
        self.assertEqual(ec_meta['参考行数'],5)
        self.assertEqual(ec_meta['实测参考最大值'],800)
        self.assertEqual(ec_meta['末档封闭上限M'],3000)
        self.assertEqual(result['iwqi'].loc[5,'q_EC'],0)
        self.assertTrue(result['iwqi'].loc[5,'EC_超参考上限'])
        self.assertIn('IWQI_PCA本地',result['full'])


if __name__=='__main__': unittest.main()
