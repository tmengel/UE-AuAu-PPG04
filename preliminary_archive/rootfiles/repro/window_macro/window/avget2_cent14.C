#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent14()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-236198.4,225.6143,1338464);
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
   
   Double_t g_avg_et2_cent14_fx1135[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent14_fy1135[8] = { 353.9256, 3256.372, 44036.83, 216378.8, 589682.7, 1145210, 1777514, 1045001 };
   Double_t g_avg_et2_cent14_fex1135[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent14_fey1135[8] = { 0.4987245, 5.420363, 79.57433, 407.13, 1133.905, 2238.55, 3510.021, 2085.69 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent14_fx1135,g_avg_et2_cent14_fy1135,g_avg_et2_cent14_fex1135,g_avg_et2_cent14_fey1135);
   gre->SetName("g_avg_et2_cent14");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent141135 = new TH1F("Graph_g_avg_et2_cent141135","Graph",100,0,185.8);
   Graph_g_avg_et2_cent141135->SetMinimum(1);
   Graph_g_avg_et2_cent141135->SetMaximum(1259731);
   Graph_g_avg_et2_cent141135->SetDirectory(nullptr);
   Graph_g_avg_et2_cent141135->SetStats(0);
   Graph_g_avg_et2_cent141135->SetLineWidth(2);
   Graph_g_avg_et2_cent141135->SetMarkerStyle(20);
   Graph_g_avg_et2_cent141135->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent141135->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent141135->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent141135->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent141135->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent141135->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent141135->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent141135->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent141135->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent141135->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent141135->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent141135->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent141135->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent141135->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent141135->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent141135->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent141135->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent141135->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent141135->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent141135->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent141135);
   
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
      tex = new TLatex(0.19,0.75,"28-30%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
