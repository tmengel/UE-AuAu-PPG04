#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent14()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-12.80544,227.8704,72.56413);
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
   
   Double_t g_avg_et_cent14_fx1055[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent14_fy1055[8] = { 0.3204686, 1.266457, 3.773782, 9.379897, 17.44102, 27.94724, 40.98899, 52.53512 };
   Double_t g_avg_et_cent14_fex1055[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent14_fey1055[8] = { 0.0003031927, 0.001206364, 0.003622341, 0.009097926, 0.01708255, 0.02769312, 0.04085386, 0.05281948 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent14_fx1055,g_avg_et_cent14_fy1055,g_avg_et_cent14_fex1055,g_avg_et_cent14_fey1055);
   gre->SetName("g_avg_et_cent14");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent141055 = new TH1F("Graph_g_avg_et_cent141055","Graph",100,0,185.8);
   Graph_g_avg_et_cent141055->SetMinimum(0);
   Graph_g_avg_et_cent141055->SetMaximum(68.29565);
   Graph_g_avg_et_cent141055->SetDirectory(nullptr);
   Graph_g_avg_et_cent141055->SetStats(0);
   Graph_g_avg_et_cent141055->SetLineWidth(2);
   Graph_g_avg_et_cent141055->SetMarkerStyle(20);
   Graph_g_avg_et_cent141055->SetMarkerSize(1.2);
   Graph_g_avg_et_cent141055->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent141055->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent141055->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent141055->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent141055->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent141055->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent141055->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent141055->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent141055->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent141055->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent141055->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent141055->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent141055->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent141055->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent141055->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent141055->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent141055->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent141055->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent141055->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent141055->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent141055);
   
   gre->Draw("ap");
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
      tex = new TLatex(0.19,0.75,"28-30%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
