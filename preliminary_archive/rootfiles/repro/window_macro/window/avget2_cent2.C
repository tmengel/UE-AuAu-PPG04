#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent2()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-1524873,225.6143,8640953);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et2_cent2_fx1123[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent2_fy1123[8] = { 1518.242, 17685.3, 265379.9, 1362021, 3774427, 7393328, 1.152498e+07, 6786327 };
   Double_t g_avg_et2_cent2_fex1123[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent2_fey1123[8] = { 1.619883, 20.94077, 327.4504, 1716.375, 4823.83, 9569.748, 15047.09, 8939.031 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent2_fx1123,g_avg_et2_cent2_fy1123,g_avg_et2_cent2_fex1123,g_avg_et2_cent2_fey1123);
   gre->SetName("g_avg_et2_cent2");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent21123 = new TH1F("Graph_g_avg_et2_cent21123","Graph",100,0,185.8);
   Graph_g_avg_et2_cent21123->SetMinimum(1);
   Graph_g_avg_et2_cent21123->SetMaximum(8132661);
   Graph_g_avg_et2_cent21123->SetDirectory(nullptr);
   Graph_g_avg_et2_cent21123->SetStats(0);
   Graph_g_avg_et2_cent21123->SetLineWidth(2);
   Graph_g_avg_et2_cent21123->SetMarkerStyle(20);
   Graph_g_avg_et2_cent21123->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent21123->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent21123->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent21123->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent21123->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent21123->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent21123->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent21123->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent21123->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent21123->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent21123->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent21123->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent21123->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent21123->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent21123->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent21123->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent21123->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent21123->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent21123->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent21123->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent21123);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"4-6%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
