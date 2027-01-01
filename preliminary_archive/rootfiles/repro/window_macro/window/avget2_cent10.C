#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent10()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-446836.6,225.6143,2532081);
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
   
   Double_t g_avg_et2_cent10_fx1131[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent10_fy1131[8] = { 567.0883, 5718.241, 80831.68, 404836.7, 1111254, 2166486, 3369991, 1983123 };
   Double_t g_avg_et2_cent10_fex1131[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent10_fey1131[8] = { 0.7351868, 8.562116, 129.1805, 668.2012, 1869.218, 3701.123, 5816.762, 3461.677 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent10_fx1131,g_avg_et2_cent10_fy1131,g_avg_et2_cent10_fex1131,g_avg_et2_cent10_fey1131);
   gre->SetName("g_avg_et2_cent10");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent101131 = new TH1F("Graph_g_avg_et2_cent101131","Graph",100,0,185.8);
   Graph_g_avg_et2_cent101131->SetMinimum(1);
   Graph_g_avg_et2_cent101131->SetMaximum(2383135);
   Graph_g_avg_et2_cent101131->SetDirectory(nullptr);
   Graph_g_avg_et2_cent101131->SetStats(0);
   Graph_g_avg_et2_cent101131->SetLineWidth(2);
   Graph_g_avg_et2_cent101131->SetMarkerStyle(20);
   Graph_g_avg_et2_cent101131->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent101131->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent101131->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent101131->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent101131->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent101131->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent101131->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent101131->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent101131->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent101131->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent101131->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent101131->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent101131->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent101131->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent101131->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent101131->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent101131->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent101131->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent101131->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent101131->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent101131);
   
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
      tex = new TLatex(0.19,0.75,"20-22%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
